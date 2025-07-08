;;Old code not currently in use

;;Some old ideas for efficient evaluation of continuous Fourier transform:

/* cc -O3 -fPIC -c trig.c && ld -shared -o trig.so trig.o */

#include <math.h>
double fast_transform_amplitudes(int n, double *amplitudes, double x)
{ int j;
  double result;
  double angle;
  result = *amplitudes;		/* zero mode */

  for(j=2;j<n;j+=2) {		/* Even numbers 2 through n-2 */
    angle = j*M_PI*x;
    // sincos doesn't produce any speedup
    result += 2*(cos(angle)*amplitudes[j] + sin(angle)*amplitudes[j+1]);
  }
  return result;}
----------------------------------------------------------------------

(declaim (inline fast-transform-amplitudes))
(define-alien-routine fast-transform-amplitudes (double-float)
  (n int)
  (amplitudes (* double-float))
  (x double-float))

(load-shared-object "./trig.so")


(defun test-transform-amplitudes (amplitudes x)
  (let ((slow (slow-transform-amplitudes amplitudes x))
	(fast (transform-amplitudes amplitudes x)))
    (format t "~S ~S~%" slow fast)
    fast))


;;sin and cos require external function calls, so do the whole work in C
(defun transform-amplitudes (amplitudes x)
  (declare (type simple-array amplitudes))
  (fast-transform-amplitudes (length amplitudes)
				      (vector-sap amplitudes) ;Actual vector of data
				      x))
|#


;;Old smoothing techniques


;;;Smoothing by unrolling

;;Accepts HATS, SIGMAS and the number of points you want.  Returns new evenly spaced HATS and the
;;total length of the string.  Offsets them to the rest frame to compensate for resampling errors
;;unless you say :rest-frame nil.  If :offset t (the default), offsets point locations by half the smaller
;;of the new and the old spacing to prevent jitter when resampling evenly sampled data with commensurate spacing.
(defun resample-hats (hats sigmas points &key (offset t) (rest-frame t))
  (let ((length (aref sigmas (1- (length sigmas))))
	(new-hats (make-array points)))
    (cond ((null offset)
	   (setq offset 0))
	  ((eq offset t)
	   (setq offset (/ length (max points (length hats)) 2))))
    (loop with scan = 0
	  for point below points
	  for sigma = (+ (* point (/ length points)) offset) ;Sigma location of this point
	  do (loop while (>= sigma (aref sigmas scan)) ;Move scan so sigma_scan > sigma
		   do (incf scan))
	  do (setf (aref new-hats point) (aref hats scan))) ;Use hat ending at sigma_scan
    (values (if rest-frame (rest-frame-hats new-hats) new-hats) length)))

;;Smooth by unrolling a' into the complex plane
;;Returns an array of complex numbers giving the path, starting with the first point and not including the last,
;;the map for converting complex numbers to directions in the tangent plane, and the bending angle
(defun unroll-hats (hats)
  (let ((count (length hats)))
    (multiple-value-bind (path map last bend) (unroll-hats-1 hats)
      ;;Let the final complex value be L. We want to shift all values by some amount S,
      ;;so that the final value is just a rotated version of the initial one, i.e., L+S = bend*S.
      (let ((shift (/ last (- bend 1))))
	(dotimes (index count)		;Shift all positions
	  (setf (aref path index) (+ (aref path index) shift))))
      (values path map (phase bend)))))
    
;;Unroll path of a' into the complex plane.  The initial position is 0 and initial direction is 1.
;;Return an array of complex numbers, giving the positions starting with 0, a map for converting complex numbers to
;;directions in the tangent plane at each point, the last position (corresponding to the same a' as the initial one),
;;and the total bending angle as e^{i theta}.
;;The map is a two-dimensional array of 3vectors.  To convert a complex direction e^{i phi) at position j, we take
;; map[j,0] cos phi + map[j,1] sin phi.
;;This is somewhat complicated because of the possibility of duplicate hats coming from resampling.
(defun unroll-hats-1 (hats)
  (let* ((count (length hats))
	 (path (make-array count :element-type '(complex double-float)))
	 (map (make-array (list count 2))))
    (loop with position of-type (complex double-float) = (complex 0.0 0.0)  ;Start at origin
	  with direction of-type (complex double-float) = (complex 1.0 0.0) ;Start along real axis
	  for index from 0		;We wrap around until we find the total bending angle.  See explicit exit below
	  with previous = nil		;The different hat coming before last
	  with map-r and map-i		;Save map
	  for last = (aref hats 0) then this	   ;Immediately previous hat.  Same to start up.
	  for this = (aref hats (mod index count)) ;Get new hat.  Maybe wrap
	  for length = (spherical-angle last this) ;Length of this segment.  0 for first hat, or if identical
	  do
	  (when (plusp length)			    ;New point is different?
	    (let ((3-direction (3vector- this last))) ;Direction of kink going to this new point
	      (cond (previous			      ;Is this the first kink?
		     ;;Not first.  Turn to new direction by multiplying complex dir by e^{i angle}		   
		     (setq direction (* direction (cis (kink-kink-angle previous last this)))))
		    (t			;First kink
		     ;;Before this, we didn't know which direction we were going, so we have no maps.
		     ;;Go back and install.
		     (multiple-value-setq (map-r map-i) (make-rolling-map last 3-direction direction)) ;Map at last point
		     (dotimes (j index)	;Install map for all previous points
		       (setf (aref map j 0) map-r
			     (aref map j 1) map-i))))
	      ;;Now find map for this point
	      (multiple-value-setq (map-r map-i) (make-rolling-map this 3-direction direction)))
	    (setq previous last)			       ;Keep previous different hat for later
	    ;;We continue until you've found again the first kink that we found before.  The direction after bending for
	    ;;that came is the total bend.
	    (when (> index count)
	      (return (values path map position direction)))
	    ;;Move to next point in complex plane.  This is done the last time to advance by the kink, if any,
	    ;;which leads from the last point to the first
	    (setq position (+ position (* direction length))))
	  (when (< index count)				       ;Unless we've wrapped
	    (setf (aref path index) position)		       ;Record position in path
	    (when previous				       ;Skip this before first kink found
	      (setf (aref map index 0) map-r		       ;Otherwise install map
		    (aref map index 1) map-i))))))

;;Accepts a (normalized) a' value, an unnormalized direction in 3-space, and a complex direction corresponding to that
;;3-space direction projected into the tangent plane at a'.
;;Returns two 3vectors map-r and map-i that specify the map from complex directions to the plane, with e^{i theta}
;;mapping to map-r cos theta + map-i sin theta.
(defun make-rolling-map (hat 3-direction z)
  ;;Get component perpendicular to HAT, so it is tangent to the sphere at this position.  Normalize.
  (setq 3-direction (3vector-normalize (3vector- 3-direction (3vector-scale hat (3vector-dot hat 3-direction)))))
  (let ((sideways (3vector-cross-product hat 3-direction))) ;Unit tangent vector pointing to left of 3-direction
    ;;The complex number Z corresponds to the tangent vector 3-direction, whereas iz
    ;;corresponds to sideways.  We need to find the tangent vectors corresponding to 1 and i.
    (values (3vector- (3vector-scale 3-direction (realpart z))
		      (3vector-scale sideways (imagpart z)))
	    (3vector+ (3vector-scale sideways (realpart z))
		      (3vector-scale 3-direction (imagpart z))))))

;;Return new hats found by taking the given ones and offsetting each by mapping the corresponding offset in the complex plane
(defun roll-offset-hats (hats map offsets)
  (let* ((count (length hats))
	 (new-hats (make-array count)))
    (loop for index from 0 below count
	  for old-hat = (aref hats index)
	  for offset = (aref offsets index) ;Complex offset
	  for offset-distance = (abs offset) ;Distance to travel
	  for offset-direction = (/ offset offset-distance) ;Direction (unit-magnitude complex number)
	  for 3-offset-direction = (3vector+ (3vector-scale (aref map index 0) (realpart offset-direction))
				   (3vector-scale (aref map index 1) (imagpart offset-direction)))
	  ;;Move the original hat by the offset amount, staying on the unit sphere
	  do (setf (aref new-hats index)
		   (3vector+ (3vector-scale old-hat (cos offset-distance))
			     (3vector-scale 3-offset-direction (sin offset-distance)))))
    new-hats))

;;Smooth string by unrolling.  We unroll into the plane, smooth and reroll.
;;HATS must be an array of 2^N equally spaced points
;;Attempts to emulate gravitational damping at a length scale Gamma G mu t, so 
;;a mode of wavelength l_j = L/j with angular frequency omega_j = 2 pi j/L should be damped
;; by exp(-Gamma G mu t/l_j) = exp(-j Gamma G mu t/L) = exp(-2 pi omega_j Gamma G mu t)
;;SMOOTHING-FRACTION is Gamma G mu t/L
;;You should call us repeatedly with small smoothing fractions, not once with a large one
(defun unroll-smooth-1 (hats smoothing-fraction &key debug)
  (let ((n (length hats)))
    (unless (= n (expt 2 (round (log n 2))))
      (error "Array length was not a power of 2"))
    (multiple-value-bind (path directions theta)
	(unroll-hats hats)
      (format t "Theta = ~F~%" theta)
      (let ((data (make-array (* n 2) :element-type 'double-float)) ;Real array for NR code.
	    (offsets (make-array n :element-type '(complex double-float))))
	(loop for j below n
	      for z = (/ (aref path j) (cis (/ (* theta j) n))) ;Unrotate.
	      do (setf (aref data (* 2 j)) (realpart z) ;Store complex number as 2 reals
		       (aref data (+ 1 (* 2 j))) (imagpart z)))
	(let ((old-data (when debug (copy-seq data))))
	  (four1 data n)	    ;Fourier transform of path.  This gives F_j.  See Fourier.tex.
	  ;;DATA now contains the complex amplitudes (stored as 2 reals) for frequency numbers
	  ;;0,1,...n/2, -(n-1)/2, -(n-2)/2...-1.  It's not find whether the middle frequency is + or - n/2
	  ;;Now we must multiply by G_j, which is the damping of a mode not of frequency omega_j = 2 pi j/L
	  ;;but rather of frequency omega_j - Omega = (2 pi j - theta)/L, so we should multiply by
	  ;;exp(- |j - theta/2pi| Gamma G mu t/L).
	  ;;We need to have enough frequencies so that exactly what we do with ones near n/2 (whose signs are thus
	  ;;unclear) does not matter.
	  ;;The original zero mode (average of a') is not seen here.
	  ;;The zero-frequency component here has to do with the offset of the unrolled from the origin chosen
	  ;;by unroll-hats.  It gets smooth, because it's real frequency is not zero.
	  (loop for j below n
		with theta = 0.0			;This smooths the derotated string instead
		for freq = (if (> j (/ n 2)) (- j n) j) ;Second half of array has negative frequencies
		for gj = (exp (* -1 (abs (- freq (/ theta 2 pi))) smoothing-fraction))
		do (format t "~D: ~F~%" j gj)
		do (setf (aref data (* 2 j)) (* (aref data (* 2 j)) gj)
			 (aref data (1+ (* 2 j))) (* (aref data (1+ (* 2 j))) gj)))
	  (four1 data n :isign -1)	;Transform back
	  (when debug
	    (gnuplot 2 n
		     #'(lambda (plot point)
			 (if (eq point :title) (nth plot '("derotated" "smoothed"))
			   (case plot
			     (0 (values (aref old-data (* 2 point)) (aref old-data (1+ (* 2 point)))))
			     (1 (values (/ (aref data (* 2 point)) n) (/ (aref data (1+ (* 2 point))) n))))))
		     :prelude (format nil "set label '0' at ~F, ~F offset character 0.3,0.3~%"
				      (aref old-data 0) (aref old-data 1)) ;Mark starting end
		     :styles :linespoints)))
	(dotimes (j n)			;Convert back to complex numbers.
	  (setf (aref offsets j)	;Store amount by which each point moved during smoothing
		(- (/ (* (complex (aref data (* 2 j)) (aref data (1+ (* 2 j)))) (cis (/ (* theta j) n))) ;Rerotate
		      n)		;Remove extra factor of n present in four1 result
		   (aref path j))))
	(when debug
	  (gnuplot 2 n
		   #'(lambda (plot point)
		       (if (eq point :title) (nth plot '("original" "smoothed"))
			 (let ((result (aref path point)))
			   (when (= plot 1) (incf result (aref offsets point)))
			   (values (realpart result) (imagpart result)))))
		   :styles :linespoints :reuse nil
		   :prelude (format nil "set label '0' at ~F, ~F offset character 0.3,0.3~%"
				    (realpart (aref path 0)) (imagpart (aref path 0))))) ;Mark starting end
	(roll-offset-hats hats directions offsets))))) ;Pick up offsets and apply on unit sphere

;;top-level function.  Smooth repeatedly by small amounts.
(defun unroll-smooth (hats smoothing-fraction &optional (step-size 0.001))
  (let* ((steps (ceiling smoothing-fraction step-size))
	 (step (/ smoothing-fraction steps)))
    (loop repeat steps
	  do (setq hats (unroll-smooth-1 hats step))
	  do (format t ".") (force-output))
    (terpri)
    hats))

(defun test-unroll-hats (hats)
  (multiple-value-bind (path last theta) (unroll-hats hats)
    (declare (ignore last))
    (let ((count (length hats)))
      (gnuplot 1 (1+ count)
	     #'(lambda (plot point)
		 (declare (ignore plot))
		 (if (eq point :title) "shifted"
		   (let ((result (if (= point count) (* (aref path 0) (cis theta))
				   (aref path point))))
		     (values (realpart result) (imagpart result)))))
	     :styles :linespoints :reuse t))))

(defun test-unroll-smooth (diamond n smoothing-fraction)
  (multiple-value-bind (hats sigmas) (get-a-data diamond)
    (setq hats (resample-hats hats sigmas n))
    (test-unroll-smooth-1 hats smoothing-fraction)))

(defun test-unroll-smooth-1 (hats smoothing-fraction &optional (debug t))
  (let ((new-hats (unroll-smooth-1 hats smoothing-fraction :debug debug)))
    (plot-tangent-vectors
     (list (list (interpolate-hats hats 0.05) "original" :linespoints)
	   (list new-hats "smoothed" :linespoints))
     :loop nil :center nil;; :3d t
     )
     (values hats new-hats)
     ))

;;Smooth path of equally-spaced a' values by convolving with the narrowest possible kernel (e,1,e)/(1+2e),
;;renormalizing to the unit sphere
(defun narrow-smooth-1 (hats epsilon)
  (let* ((n (length hats))
	 (new-hats (make-array n)))
    (dotimes (index n)
      ;;We make an average of this point with weight 1 and the two neighboring points each with weight epsilon.  In
      ;;3-space we would divide by 1+2epsilon to get unit total weight.  Here we normalize the result to unit
      ;;magnitude, so the overall normalization before that does not matter.
      (setf (aref new-hats index)
	    (3vector-normalize
	     (3vector+ (aref hats index)
		       (3vector-scale (3vector+ (aref hats (mod (1+ index) n)) (aref hats (mod (1- index) n)))
				      epsilon)))))
    (rest-frame-hats new-hats)))	;Offset them all to get back to a closed loop in the rest frame

;;Smooth by something like convolution with a Gaussian of standard deviation s = smoothing-fraction*L
;;This is done by calling narrow-smooth-1 n times, where n epsilon = (1/2) (Ns/L)^2
(defun narrow-smooth (hats smoothing-fraction &optional (epsilon 0.01))
  (let* ((amount (/ (expt (* (length hats) smoothing-fraction) 2) 2)) ;n epsilon
	 (steps (ceiling amount epsilon))			      ;n
	 (non-closure (/ (3vector-length (3vector-total hats)) (length hats))))
    (unless (< non-closure 1e-4)
      (error "Your string is not in the rest frame.  Length of offset ~S" non-closure))
    (format t "~D steps with epsilon = ~G~%" steps epsilon)
    (dotimes (step steps)
      (setq hats (narrow-smooth-1 hats (/ amount steps)))
      (when (zerop (mod step 100))
	(format t "~D " step) (force-output)))
    (terpri))
  hats)

;;Called by plotting code, etc.
(defun do-narrow-smooth (hats sigmas standard-deviation spacing)
  (let* ((length (aref sigmas (1- (length sigmas))))
	 (points (ceiling length spacing))
	 (hats (resample-hats hats sigmas points)))
    (narrow-smooth hats (/ standard-deviation length))))

(defun test-narrow-smooth (hats amount &key interpolate (epsilon 0.001))
  (let ((new-hats (narrow-smooth hats amount epsilon)))
    (plot-tangent-vectors
     (list (list (if interpolate (interpolate-hats hats interpolate) hats)
		 "original" :linespoints)
	   (list new-hats "smoothed" :linespoints))
     :loop t ;; :axes nil
     )
#|
    (plot-fourier-magnitudes
     (list (fourier-component-magnitudes
	    (get-fourier-components hats (evenly-spaced-sigmas 1.0 (length hats)) 64))
	   (fourier-component-magnitudes
	    (get-fourier-components new-hats (evenly-spaced-sigmas 1.0 (length new-hats)) 64)))
     (list "old" "new"))
|#
    ))
	   


;;Constrained smoothing of Fourier components

;;Call function with constraint number (0...4N), factor, flag1 (true=B,false=A), j, flag2, k
;;The constraint is than the sum of factor*(A or B)_j*(A or B)_k.
;;j and k run from 0 to nn, but we never actually call the function with zero indices, because B_0 = 0 always
;;and A = 0 in the rest frame.
;;Rather than being smart, we don't merge A_j A_k with A_k A_j, but call the function twice.
(defun map-unit-magnitude-constraints-vector (function nn)
  (flet ((do-it (r factor jab j kab k)	;Fold negative indices
	   (unless (or (zerop j) (zerop k)) ;Don't call at all with 0 indices
	   (when (and jab		;Using B?
		      (minusp j))
	     (setq factor (- factor)))
	   (when (and kab		;Using B?
		      (minusp k))
	     (setq factor (- factor)))
	   (funcall function r factor jab (abs j) kab (abs k)))))
    (loop for m to (* 2 nn)	;2N+1 involving A with A and B with B
	  do (loop for n from (- m nn) to nn
		   do (do-it m 1 nil n nil (- m n)) ;alpha_n . alpha_m-n
		   do (do-it m -1 t n t (- m n)))) ;beta_n . beta_m-n
    (loop for m from 1 to (* 2 nn)	;2N cross constraints
	  do (loop for n from (- m nn) to nn
					;2 alpha_n . beta_m-n.  The two terms in Brown and Delaney give the same sum.
		   do (do-it (+ m nn nn) 2 nil n t (- m n))
	  ))))

;;;;Call function with constraint number (0...4N), factor, slot1 (0...6N-1), slot2
;;The constraint is than the sum of factor*component in slot1*component in slot2.
(defun map-unit-magnitude-constraints (function nn)
  (map-unit-magnitude-constraints-vector
   #'(lambda (r factor jab j kab k)
       (dotimes (coordinate 3)
	 (funcall function r factor (Fourier-ab-index jab j coordinate) (Fourier-ab-index kab k coordinate))))
   nn))

;; Return vector of 4N+1 values (that should be 0) of the constraints
(defun unit-magnitude-constraints (components)
  (let* ((n (Fourier-components-n components)) ;number of frequencies
	 (constraints (make-array (1+ (* n 4)) :element-type 'double-float :initial-element 0.0)))
    (map-unit-magnitude-constraints
     #'(lambda (r factor slot1 slot2)
	 (incf (aref constraints r) (* factor (aref components slot1) (aref components slot2))))
     n)
    (decf (aref constraints 0) 4.0)	;Constraint 0 should be 4, others 0
    constraints))

;;Return a 6Nx6N matrix whose first 4N+1 rows for the gradients in 6N-dimensional space of the constraints at
;;a given place and whose bottom 2N-1 rows are 0 (because that's what we need for svdcmp).
(defun constraint-gradient-matrix (components)
  (let* ((n6 (length components))
	 (nn (Fourier-components-n components))
	 (gradient (make-array (list n6 n6) :element-type 'double-float :initial-element 0.0)))
    (map-unit-magnitude-constraints
     #'(lambda (r factor slot1 slot2)
	 ;;The constraint is the sum of factor*component in slot1*component in slot2.
	 ;;The gradient of the constraint thus has factor*component in slot1 in slot2, plus the reverse
	 (incf (aref gradient r slot2) (* factor (aref components slot1)))
	 (incf (aref gradient r slot1) (* factor (aref components slot2))))
     nn)
    gradient))
    	  
;;When we get a finite number of Fourier components, they don't meet the constraints for unit magnitude.
;;Here we find a nearby point on the unit-magnitude constraint surface
(defun constrain-Fourier-components (components)
  (let ((new-components (make-array (length components) :element-type 'double-float))) ;copy components so we can modify
    (dotimes (i (length components))
      (setf (aref new-components i) (aref components i)))
    (setq components new-components))
  (loop with n6 = (length components)		;Number of numbers we are solving for
	with nn = (Fourier-components-n components)	     ;Number of frequencies
	with y = (make-array n6 :element-type 'double-float)
	repeat 10
	for values = (unit-magnitude-constraints components) ;Find current constraint values
	do
      (format t "Total constraints ~F~%" (sqrt (loop for value across values sum (* value value)))) ;Euclidean distance
      (multiple-value-bind (u w v) (svdcmp (constraint-gradient-matrix components)) ;Decompose augmented gradient matrix
	  (loop for i below n6
		if (< (abs (aref w i)) 1d-12) ;We should have 2N-1 values zero except for floating point error
		count t into zero-count
		and do (setf (aref y i) 0.0)
		else do (setf (aref y i) ;Not zero, do multiplication
			      (loop for j below (1+ (* nn 4))			  ;Skip zero elements of values
				    sum (/ (* (aref u j i) (aref values j)) (aref w i)))) ;y = (1/w) U^T b
		finally (unless (= zero-count (- (* 2 nn) 1))
			   (error "We expected ~D singular values from svdcmp, but there were ~D"
				  (- (* 2 nn) 1) zero-count)))
	  (loop for i below n6		;Compute and take Newton step
		do (decf (aref components i) (loop for j below n6
						   sum (* (aref v i j) (aref y j))))))) ;delta-x = - V (1/w) U^T b
  components)
      
;;Attempts to emulate gravitational damping at a length scale smoothing-length = Gamma G mu t.  If there were
;;no constraints, a mode of wavelength l_j = L/j would be damped by exp(-Gamma G mu t/l_j) = exp(-j Gamma G mu t/L)
;;This can be accomplished by integrating the differential equations a_j' = -j a_j for  x = 0 ... Gamma G mu t/L,
;;where a_j is the amplitude of mode with harmonic number j.  Instead of this flow, we use the flow generated by
;;projecting these set of a_j' onto the constraint surface.
;;Return new HATS, SIGMAS with even spacing.
;;We don't keep the zero-mode, so if the a' values don't integrate to zero, strange things will result.
(defun constrained-smooth-data (hats sigmas smoothing-length spacing max-n &key (wiggliness-accuracy 1e-4))
  (let* ((n6 (* max-n 6))					 ;Number of components
	 (l (aref sigmas (1- (length sigmas))))			;Length of loop
	 (components (get-fourier-components hats sigmas max-n)) ;Get the 6N components
	 (path nil))
    (let ((original-magnitudes (fourier-component-magnitudes components)))
      (format t "Original: ~A~%" original-magnitudes)
      (format t "Wiggliness ~F~%" (fourier-wiggliness original-magnitudes))
      (setq components (constrain-fourier-components components))	 ;Move to constraint surface
      (push (list 0.0 components) path)
      (let ((constrained-magnitudes (fourier-component-magnitudes components)))
	(format t "Constrained: ~A~%" constrained-magnitudes)
	(format t "Wiggliness ~F~%" (fourier-wiggliness constrained-magnitudes))
	;;Now we integrate the differential equation until the string has been smoothed the desired amount
	(loop with x = 0.0		;This is the independent variable, but it isn't really used
	      ;;The goal is to increase the wiggliness by smoothing-length/L
	      with start-wiggliness = (Fourier-wiggliness constrained-magnitudes)
	      with goal-wiggliness = (Fourier-wiggliness-goal constrained-magnitudes (/ smoothing-length L))
	      with wiggliness = start-wiggliness
	      with efficiency = 1.0				      ;Progress made in smoothing, divided by stepsize
	      with dydx = (make-array n6 :element-type 'double-float) ;Vector of derivatives
	      with yscal = (make-array n6 :element-type 'double-float :initial-element 1.0) ;Error scaling matrix
	      with h = (/ smoothing-length l 10)					    ;Stepsize
	      with eps = 1e-4								    ;Accuracy goal
	      initially (format t "Wiggliness goal ~F~%" goal-wiggliness)
	      when (< h 1e-8) do (error "Step size too small")
	      do
	      (constrained-smooth-direction x components dydx) ;Compute initial derivatives
	      (multiple-value-bind (new-components new-x h-did new-h) ;Do one RK step.
		  (rkqc components dydx x h eps yscal #'constrained-smooth-direction)
		(let ((values (unit-magnitude-constraints components)))
		  (format t "Constraints: ~F~%" (sqrt (loop for value across values sum (* value value)))))
		(push (list new-x new-components) path)
		(let ((new-wiggliness (Fourier-wiggliness (Fourier-component-magnitudes new-components)))) ;How far did we get?
		  (setq efficiency (/ (- wiggliness new-wiggliness) h-did)) ;Recompute efficiency
		  (format t "Actual stepsize ~F; efficiency was ~F~%" h-did efficiency)
		  (when (minusp efficiency)
		    (format t "Smoothing made string less smooth~%")
		    (let ((old (Fourier-component-magnitudes components))
			  (new (Fourier-component-magnitudes new-components)))
		      (format t "Old wiggliness = ~F~%" (Fourier-wiggliness old))
		      (format t "Mags: ~S~%" old)
		      (format t "New wiggliness = ~F~%" (Fourier-wiggliness new))
		      (format t "Mags: ~S~%" new)
		      (format t "Old-New: ~S~%" (mapcar #'- old new)))
;;		    (plot-Fourier-magnitudes-fit
;;		     (nreverse (loop for (x components) in path collect (Fourier-component-magnitudes components)))
;;		     (nreverse (loop for (x) in path collect (format nil "~8F" x))))
;;		     (list (Fourier-component-magnitudes components)
;;			   (Fourier-component-magnitudes new-components))
;;		     (list "old" "new"))
;;		    (show-constraint-nullspace components)
		    (error "Smoothing step made string less smooth"))
		  (cond ((< (/ (abs (- new-wiggliness goal-wiggliness)) (- start-wiggliness goal-wiggliness))
			    wiggliness-accuracy) ;Close enough to goal?
			 (setq x new-x	;Advance to final result
			       components new-components)
			 (loop-finish))
			((< new-wiggliness goal-wiggliness) ;Overshoot?
			 (format t "Overshoot ~%")
			 (setq h (/ (- wiggliness goal-wiggliness) efficiency))) ;Redo step with smaller h
			(t							 ;Still moving forward normally
			 ;;NEW-H is the largest stepsize that RKQC thinks we can reasonably take.
			 ;;But we do not want to overshoot
			 (setq h (min new-h (/ (- new-wiggliness goal-wiggliness) efficiency))
			       x new-x	;Advance to next step
			       components new-components
			       wiggliness new-wiggliness))))))
	(let ((values (unit-magnitude-constraints components)))
	  (format t "Constraints after smoothing: ~F~%" (sqrt (loop for value across values sum (* value value)))))
	(format t "Wiggliness ~F~%" (fourier-wiggliness (fourier-component-magnitudes components)))
	;;Plot results.
	(let ((final-magnitudes (fourier-component-magnitudes components))
	      (desired-magnitudes (loop for magnitude in constrained-magnitudes
					for j from 1
					collect (* magnitude (exp (* -1 j (/ smoothing-length l)))))))
	  (plot-Fourier-magnitudes (list original-magnitudes constrained-magnitudes
					 final-magnitudes desired-magnitudes)
				   (list "original" "constrained" "final" "desired")))
	(string-from-Fourier-components components l (ceiling l spacing)) ;Returns new HATS, SIGMAS
	))))


(defun test-constrained-smooth (diamond max-n smoothing-scale &optional (points 500))
  (let* ((l (loop-length diamond)))
    (multiple-value-bind (hats sigmas) (get-a-data diamond)
      (let ((new-hats (constrained-smooth-data hats sigmas smoothing-scale (/ l points) max-n)))
	(plot-tangent-vectors
	 (list (list hats "original" :lines)
	       (list new-hats "smoothed" :lines))
	 :loop t)
	))))

(defun test-Fourier-constraints (diamond max-n)
  (multiple-value-bind (hats sigmas) (get-a-data diamond)
    (let* ((components (get-fourier-components hats sigmas max-n))
	 (constraints (unit-magnitude-constraints components)))
;;    (format t "~S~%" constraints)
    (sqrt (loop for value across constraints sum (* value value)))))) ;Return total constraints
    

(defun show-constraint-nullspace (components)
  (format t "Components:~% ~{~8F ~8F ~8F ~8F ~8F ~8F~%~}~%" (concatenate 'list components))
  (let* ((n6 (length components))
	 (nn (Fourier-components-n components)))
    (multiple-value-bind (u w v) (svdcmp (constraint-gradient-matrix components)) ;Decompose augmented gradient matrix
      (declare (ignore u))
      (loop for i below n6
	    if (< (abs (aref w i)) 1d-12) ;We should have 2N-1 values zero except for floating point error
		  count t into zero-count
		  and do (format t "~{~8F ~8F ~8F ~8F ~8F ~8F~%~}~%"
				 (loop for j below n6
				       collect (aref v j i)))
				 
	  finally (unless (= zero-count (- (* 2 nn) 1))
			   (error "We expected ~D singular values from svdcmp, but there were ~D"
				  (- (* 2 nn) 1) zero-count))))))

;;Test the old way of doing things from the point of view of Fourier components
(defun test-Fourier-projection (diamond max-n standard-deviation points)
  (multiple-value-bind (hats sigmas) (get-a-data diamond)
    (let* ((l (aref sigmas (1- (length sigmas)))) ;Length of string
	   (components (get-fourier-components hats sigmas max-n))
	   (n6 (* max-n 6))
	   (smoothed-components (make-array n6 :element-type 'double-float))
	   (old-magnitudes (Fourier-component-magnitudes components)))
      (loop for i below n6
	    for n = (1+ (floor i 6))						 ;Harmonic number
	    with expt1 = (* -2 (expt (* pi (/ standard-deviation l)) 2)) ;exponent except for j^2
					;Total scaling = (1/omega_j)exp(...j^2)
	    do (setf (aref smoothed-components i) (* (aref components i) (exp (* expt1 (expt n 2))))))
      (format t "Old: ~S~%" old-magnitudes)
      (let ((values (unit-magnitude-constraints components)))
	(format t "Old Constraints: ~F~%" (sqrt (loop for value across values sum (* value value)))))
      (let ((smoothed-magnitudes (Fourier-component-magnitudes smoothed-components)))
	(format t "Smoothed: ~S~%" smoothed-magnitudes)
	(let ((values (unit-magnitude-constraints smoothed-components)))
	  (format t "Smoothed Constraints: ~F~%" (sqrt (loop for value across values sum (* value value))))))
      (multiple-value-bind (new-hats new-sigmas)
	  (string-from-Fourier-components smoothed-components l points)
	(plot-list (loop for j below points collect (3vector-length (aref new-hats j))))
	(dotimes (j points)		;Normalize by projection
	  (setf (aref new-hats j) (3vector-normalize (aref new-hats j))))
	(let* ((normalized-components (get-fourier-components new-hats new-sigmas max-n)) ;Now get components again
	       (normalized-magnitudes (Fourier-component-magnitudes normalized-components)))
	  (format t "Normalized: ~S~%" normalized-magnitudes)
	  (let ((values (unit-magnitude-constraints normalized-components)))
	    (format t "Normalized Constraints: ~F~%" (sqrt (loop for value across values sum (* value value)))))))
      (multiple-value-bind (hats sigmas) (get-a-data diamond :smooth-range standard-deviation
						     :smooth-interval (/ l points))
	(let* ((old-code-components (get-fourier-components hats sigmas max-n))
	       (old-code-magnitudes (Fourier-component-magnitudes old-code-components)))
	  (format t "Old-code: ~S~%" old-code-magnitudes)
	  (let ((values (unit-magnitude-constraints old-code-components)))
	    (format t "old-code Constraints: ~F~%" (sqrt (loop for value across values sum (* value value))))))))))

;;Bind to T to turn off application of constraints.  Then you can test that the smoothing exactly yields
;;what should.
(defvar *unconstrained-smoothing* nil)

;;This is the DERIVS function for numerical recipes differential equation solvers.  It stores the flow direction in
;;DIRECTION.  The desired direction has each component multiplied by that component times minus its harmonic number.  
;;We then project this parallel to the constraint surface.
;;Try: first scale by current value
(defun constrained-smooth-direction (x components direction)
  (declare (optimize speed)
	   (type (simple-array double-float (*)) components direction))
  (declare (ignore x))					    ;Independent variable does not enter
;;  (format t "~%Components:~% ~{~8F ~8F ~8F ~8F ~8F ~8F~%~}" (concatenate 'list components))
  (let* ((n6 (length components))			    ;Number of variables
	 (nc (1+ (* 4 (Fourier-components-n components))))) ;Number of constraints
    (declare (fixnum nc n6))
    (loop for index below n6				    ;Fill in desired direction
	  for j = (1+ (floor index 6))			    ;frequency number
	  do (setf (aref direction index) (* -1.0 j)))
    (let* ((gradients (constraint-gradient-matrix components)) ;Matrix of constraint gradients (in first nc rows)
	   (a (locally (declare (sb-ext:muffle-conditions sb-ext:compiler-note)) ;Avoid warning about non-constant dims
		(make-array (list nc nc) :element-type 'double-float)))
	   (indx (make-array nc :element-type '(unsigned-byte 16))) ;Permutation index for LUDCMP
	   (vv (make-array nc :element-type 'double-float))	;Temporary array for LUDCMP
	   (b (make-array nc :element-type 'double-float)))
      (declare (type (simple-array double-float (*)) vv b)
	       (type (simple-array double-float (* *)) gradients a))
      (dotimes (j n6)
	(dotimes (r nc)
	  (setf (aref gradients r j) (* (aref gradients r j) (aref components j)))))
;;      (format t "Unconstrained:~% ~{~8F ~8F ~8F ~8F ~8F ~8F~%~}" (concatenate 'list direction))
      (unless *unconstrained-smoothing*
	(dotimes (r nc)			;A = N N^T, where N is gradient matrix
	  (dotimes (s nc)
	    (setf (aref a r s) (loop for j below n6 sum (* (aref gradients r j) (aref gradients s j)) double-float))))
	(dotimes (r nc)			;B = effect of proposed direction on constraints
	  (setf (aref b r) (loop for index below n6
				 sum (* (aref gradients r index) (aref direction index)) double-float)))
	(unless (ludcmp a indx vv) (error "LUDCMP failed"))
	(lubksb a indx b)		;Now A b = effect of motion in direction
	(dotimes (j n6)			;Adjust direction so that it does not violate constraints at first order
	  (decf (aref direction j) (loop for r below nc sum (* (aref gradients r j) (aref b r)) double-float))))
      ;;      (format t "Constrained:~% ~{~8F ~8F ~8F ~8F ~8F ~8F~%~}" (concatenate 'list direction))
      (dotimes (j n6)
	(setf (aref direction j) (* (aref direction j) (aref components j))))
      t)))




;;Some old version of this function
(defun check-for-intersections (diamond &optional predecessor-diamond)
  (do-diamond-cells-diamonds (d diamond)
     (if (diamond-abandoned-p d) (error "~D is abandoned" d)
       (unless (or (eq d diamond)		;Can't intersect ourselves.
		   (eq d (diamond-se diamond)) ;Should not compare adjacents ones neither
		   (eq d (diamond-sw diamond))
		   (eq d predecessor-diamond) ;Should not compare with the predecessor neither
		   (eq (diamond-right d) (diamond-left diamond)) ;Should not compare the ones that are already touching at a point.
		   (eq (diamond-left d) (diamond-right diamond))
		   (eq (diamond-start d) (diamond-start diamond)))	;should not compare diamonds just produced at intersection (they share start pt.)
	 (let ((intersection (handle-possible-intersection diamond d)))
	   ;;If intersection, make sure it is inside the other diamond.  We don't have to check that is inside
	   ;;our diamond, because that diamond was just created (by us or someone else), so isn't cut.
	   (when (and intersection 
		      (check-intersection-in-my-future intersection)) ;is it in my volume and in the future?
	     (new-intersection intersection)))))))


;;Brute force computation, not using Fourier transforms (except for smoothing)
;;We compute N spacings with values 0...jL/2N, with N determined by smoothing scale.
;;First we smooth and resample to have uniform spacing, so that the computation is fast
(defun slow-two-point-function-a (diamond &key smooth)
  (let* ((hats (get-a-data diamond :smooth-range smooth :smooth-interval smooth))
	 (n2 (length hats))		;See what we actually got
	 (n (floor n2 2))
    	 (data (make-array n :element-type 'double-float)))
;;    (plot-tangent-vectors (list (list hats "a'" :linespoints)))
    (dotimes (j n)
      (setf (aref data j)
	    (/ (loop for i below n2
		     sum (3vector-dot (aref hats i) (aref hats (mod (+ i j) n2))))
	       n2)))
    data))

(defun plot-slow-two-point-function (diamond &rest gnuplot-keys &key smooth &allow-other-keys)
  (let* ((length (loop-length diamond))
	 (data (slow-two-point-function-a diamond :smooth smooth)))
    (apply #'gnuplot 1 (length data)
	   #'(lambda (plot point)
	       (declare (ignore plot))
	       (unless (eq point :title)
		 (values (/ (* point length) 2 (length data)) (aref data point))))
	   gnuplot-keys)))

;;An older, even slower version. This does much more complicated things.
;; finds the spatial two-point function for any positive real comoving displacement
;; given by sigma on the loop given by path
;; This is a normalized integral over dsigma' of a'(sigma') . a'(sigma' + sigma)
;; Outputs an array containing: <aa> <bb> total-length
(defun slow-two-point-function (path path-length sigma ensemble-goal)
  (assert (>= (/ path-length 2.0) sigma))
  (let* ((segments (length path))
	 (offset (random segments))
	 (min-segments ensemble-goal)		;use at least this many segments if possible
	 (function (make-array 3 :element-type 'double-float :initial-element 0d0))
	 (string-length 0.0))
    (loop with i = 0
	  while (< i segments)		;full loop integrated when all segments have been used
	  while (or (< i min-segments)
		    (< (/ string-length sigma) (/ ensemble-goal 2.0)))
	  with sigma-i = 0.0
	  with sigma-j = 0.0
	  with j = 0
	  with dL-j
	  with segment-j = (loop for j0 below segments
				 for segment = (nth (mod (+ j0 offset) segments) path)
				 do (setq dL-j (apply #'path-segment-length segment))
				 unless (< (+ sigma-j dL-j) sigma) ;initial segment-j is the one a distance sigma from start of path
				   return segment
				 do (incf j)
				 do (incf sigma-j dL-j)
				 finally (error "never found starting segments ~D apart" sigma))
	  with prior-limiting-kink = :left
	  with measure
	  for segment-i = (nth (mod (+ i offset) segments) path)
	  for dL-i = (apply #'path-segment-length segment-i)
	  for a-i = (3vector-normalize (4to3vector (diamond-a (car segment-i))))
	  for a-j = (3vector-normalize (4to3vector (diamond-a (car segment-j))))
	  for a-integrand = (3vector-dot a-i a-j)
	  for b-i = (3vector-normalize (4to3vector (diamond-b (car segment-i))))
	  for b-j = (3vector-normalize (4to3vector (diamond-b (car segment-j))))
	  for b-integrand = (3vector-dot b-i b-j)
	  ;do (assert (<= i j))
	  do (cond ((<= (+ sigma-j dL-j) (+ sigma-i dL-i sigma))			;right end of sigma-interval limited by kink at j+1
		    (setq measure (if (eq prior-limiting-kink :right) dL-j (- (+ sigma-j dL-j) (+ sigma sigma-i))))
		    (setq prior-limiting-kink :right)
		    (incf sigma-j dL-j)
		    (incf j)
		    (setq segment-j (nth (mod (+ j offset) segments) path))
		    (setq dL-j (apply #'path-segment-length segment-j)))              ;update right (j) segment
		   (t			                                        ;left end of sigma-interval  hits kink at i+1
		    (setq measure (if (eq prior-limiting-kink :left) dL-i (- (+ sigma-i dL-i sigma) sigma-j)))
		    (setq prior-limiting-kink :left)
		    (incf sigma-i dL-i)
		    (incf i)))
	  (incf (aref function 0) (* a-integrand measure))
	  (incf (aref function 1) (* b-integrand measure))	     
	  (incf string-length measure))
    (when (plusp string-length)
      (setf (aref function 0) (/ (aref function 0) string-length))
      (setf (aref function 1) (/ (aref function 1) string-length)))
    (setf (aref function 2) string-length)
    function))

|#

;;Direct plotting of power

;;Plot power spectra.  SPECS is a list of (DIRECTORY . TIMES).  To use loaded data, you can have DIRECTORY = NIL
;;and one time.
(defun plot-power-1 (specs
		   &rest gnuplot-keys
		   &key (k-min 1d-2)	;Minimum k for binning
		   (k-max 1d5)		;Maximum k for binning
		   extend-k		;If set, actually compute all the way through this number or k-max
		   (k-bins 40)
		   (min-length 3.0)	;minimum loop size to use in units of horizon size (time)
		   (scaling t)		;Use scaling units: x-axis is kt, and k-min and k-max are in kt as well
		   &allow-other-keys)
  (when (eq extend-k t)
    (setq extend-k k-max))
  (let* ((*allow-missing-predecessor-files* t)
	 (data-list		;List of (directory time P(k) k)
	  (loop for (directory . times) in specs
		append
	   (loop for time in times
		 when directory		;Read data
		 do (read-dumps directory :time time)
		 collect (list* directory time 
			   (multiple-value-list ;P(k) and ks
			    (bin-power (* min-length time) ;Find spectrum.  If scaling, returned bins are in kt
				       (if scaling (/ k-min time) k-min) (if scaling (/ k-max time) k-max)
				       k-bins :extend-k (if scaling (and extend-k (/ extend-k time)) extend-k))))))))
    (apply #'gnuplot (length data-list) k-bins
	   #'(lambda (plot point)
	       (destructuring-bind (directory time p k) (nth plot data-list)
		 (if (eq point :title) (format nil "~A at ~A" directory (format-float-reasonably time))
		   (let ((power (aref p point))
			 (k (aref k point)))
		     (and (plusp power) ;don't plot points with no data
			  (values (if scaling (* k time) ;Convert to kt for horizontal axis
				    k)
				  power))))))
	   :logscale '(:x :y)
	   :xlabel (if scaling "kt" "k")
	   :ylabel "P(k)"
	   :styles :linespoints
	   gnuplot-keys)))


#|

;; reads the outputed loop spectrum and plots it
;;If DIRECTORY is NIL, use previous load.  Only loops longer than L-MIN and later than T-MIN are retained, so if you decrease
;;thess value, you will need to read the loops again.
(defun old-loops-graph (directory
			&rest gnuplot-keys
			&key t-bins l-bins t-min t-max l-min l-max loglog energy verbose &allow-other-keys)
  (when directory
    (setq *loop-spectrum* (read-loop-spectra directory :l-min l-min :t-min t-min)))
  (let* ((pairs *loop-spectrum*)
	 (total-energy (reduce #'+ (mapcar #'first pairs)))
	 (smallest (reduce #'min (mapcar #'first pairs)))
	 (biggest (reduce #'max (mapcar #'first pairs)))
	 (l-min (or l-min smallest))
	 (l-max (or l-max (* (+ 1 fudge-global-coordinates) 
				   biggest))) ;fudge factor puts longest into last bin
	 (earliest (reduce #'min (mapcar #'second pairs)))
	 (latest (reduce #'max (mapcar #'second pairs)))
	 (t-max (or t-max (* (+ 1 fudge-global-coordinates) 
				   latest))) ;fudge factor puts latest into last bin
	 (t-min (or t-min earliest))
	 (t-bins (or t-bins (ceiling (log t-max 2))))
	 (l-bins (or l-bins (ceiling (sqrt (/ (length pairs) t-bins)))))
	 (function (make-array (list t-bins l-bins)))
	 (l-bin-size (/ (log (/ l-max l-min)) l-bins))
	 (t-bin-size (/ (log (/ t-max t-min)) t-bins))
	 (graphed-energy 0.0)
	 (pictured 0))
    (when verbose (print (sort (mapcar #'first pairs) #'<)))
    (format t "~% Total number of loops is ~D" (length pairs))
    (format t "~% Total energy in loops is ~D" total-energy)
    (format t "~% Minimum loop length is ~D" smallest)
    (format t "~% Maximum loop length is ~D" biggest)
    (format t "~% Earliest loop at t = ~D" earliest)
    (format t "~% Last loop at t = ~D" latest)
    (format t "~% ~D different logarithmic time bins" t-bins)
    (format t "~% ~D different logarithmic length bins" l-bins)
    (loop for (length time) in pairs
	  when (and (<= l-min length l-max) (<= t-min time t-max))
	  do (let ((l-bin (floor (log (/ length l-min)) l-bin-size))
		   (t-bin (floor (log (/ time t-min)) t-bin-size)))
	       (unless (and (>= t-bin 0) (< t-bin t-bins)
			  (>= l-bin 0) (< l-bin l-bins))
		 (error "Invalid bin specification ~S -> ~S, ~S -> ~S" length l-bin time t-bin))
	       (incf (aref function t-bin l-bin) (if energy length 1))
	       (incf pictured)
	       (incf graphed-energy length)))
    (format t "~% Total number of graphed loops is ~D" pictured)
    (format t "~% Total energy in graphed loops is ~D" graphed-energy)
    (apply
     #'gnuplot
     t-bins
     l-bins
     #'(lambda (plot point)
	 (if (eq point :title) (format nil "time ~5F to ~5F" 
				       (* t-min (exp (* (/ plot t-bins) (log (/ t-max t-min)))))
				       (* t-min (exp (* (/ (+ 1 plot) t-bins) (log (/ t-max t-min))))))
	   (values-list (list (* l-min (expt (/ l-max l-min) (/ (+ point 0.5) l-bins))) (aref function plot point) 0))))
     :styles :linespoints
     :title (if energy "Energy in Loops Produced per Logarithmic Length interval" "Number of Loops Produced per Logarithmic Length Interval")
     :logscale (if loglog (list :x :y) :x)
     :xrange (cons l-min l-max)
     :xlabel "l" :ylabel (if energy "E" "n")
     gnuplot-keys)))
|#

;;Read information flow distance from worker files, combine into one file in top directory
(defun process-information-flow-distance (directory &key t-max)
  (setq directory (merge-pathnames directory batch-root-directory))
  (let* ((info (read-run-info-file directory))
	 (start (run-info-dump-start info))
	 (start-time (run-info-dump-start info))
	 (step (run-info-dump-interval info))
	 (total-size (run-info-total-size info)))
    (unless start
      (error "Information flow distances were not dumped in ~A" directory))
    (let* ((end (or t-max (+ start-time total-size)))
	   (ntimes (ceiling (- end start) step))
	   (data (make-array ntimes :initial-element 0.0)))
      (with-group-write-access
       (with-open-file (out-stream (information-flow-distance-file directory) :direction :output :element-type '(unsigned-byte 64)
				   :if-does-not-exist :create :if-exists :supersede)
	 (loop for worker from 0
	       as file = (information-flow-distance-file directory worker)
	       while (probe-file (worker-subdirectory directory worker)) ;Stop if directory was never created
	       do (with-open-file (stream file :element-type '(unsigned-byte 64) :if-does-not-exist nil)
		    (cond (stream
			   (format t "~D " worker) (force-output)
			   (process-information-flow-distance-1 stream data start step))
			  (t (format t "No such file: ~A~%" file))))) ;Some workers might never have started
	 (loop for index below ntimes
	       for time from start-time by step
	       do (write-double time out-stream)
	       do (write-double (aref data index) out-stream)
	       ))))))

;;Read one info-flow-distance file and maximize information flow distance in array data
(defun process-information-flow-distance-1 (stream data start step &optional)
  (let (information-flow-distance time)
    (handler-case
	(loop
	 (tagbody
	  (setq time nil)		;Mark that we are reading new entry
	  (setq time (read-double stream)) ;Time as per file
	  time-read
	  (cond ((and (>= time start)	;Check if it looks valid
		      (fudge= time (round time) 1e-14)) ;Must be an integer
		 (setq information-flow-distance (read-double stream))
		 (cond ((zerop information-flow-distance))
		       (t
			(let ((index (round (- time start) step)))
			  (when (< index (length data))
				   (when (> information-flow-distance (aref data index))
				     (setf (aref data index) information-flow-distance))
				   )))))
		(t			;Bogus time
		 (warn "Time ~D does not seem reasonable.  Skipping this number" time)))))
      (end-of-file ()
        (when time			;Ran out after reading half entry?
	  (warn "File ended without information flow distance for time ~S.  Ignoring it." time)
	  )))))

(defun bin-power (k-min k-max k-bins &key extend-k (min-length *total-size*))
  (let ((data (make-array k-bins :element-type 'double-float :initial-element 0d0))
	(counts (make-array k-bins :element-type 'fixnum :initial-element 0)) ;Number of samples in each bin
	(ks (make-array k-bins :element-type 'double-float :initial-element 0d0))) ;Total of k values in each bin
    (map-string-paths
     #'(lambda (&rest ignore) (declare (ignore ignore))) ;Ignore open strings
     #'(lambda (diamond)				 ;Loops
	 (let ((l (loop-length-and-count-a diamond)))
	   (when (> l min-length)	;Only include long loops
	     (mirror-images		;A and B
	      (bin-power-1 data counts ks k-min k-max k-bins (loop-power-a diamond extend-k) l))))))
    (loop for index below k-bins	;Average power
	  for count = (aref counts index)
	  when (plusp count)
	  do (setf (aref data index) (/ (aref data index) count)
		   (aref ks index) (/ (aref ks index) count)))
    (values data ks)))

;;Adaptive spherical integration
;;Split only if one of the points is closer to the center of the triangle
;;than threshold*(distance from center to point of triangle)
(defun adaptive-triangulate-sphere (points threshold levels min-levels)
  (let ((result (split-triangulation (icosahedron) levels
				     #'(lambda (a b c)
					 (let ((center (3vector-normalize (3vector+ a b c))))
					   (loop for point across points ;Brute force scan
						 thereis (< (spherical-angle center point) ;Split if any close point
							    (* (spherical-angle center a) threshold)))))
				     min-levels)))
    (format t "~D triangles out of ~D~%" (length result) (* 20 (expt 4 levels)))
    result))


;;Split only if there is a a' or b' within distance threshold*(distance from center to point of triangle)
(defun adaptive-spherical-integral-1 (a-hats b-hats function max-split-levels &optional (threshold 1.5) (min-split-levels 2))
  (loop for (a b c) across (adaptive-triangulate-sphere (concatenate 'vector a-hats b-hats) threshold max-split-levels
							min-split-levels)
	for center = (3vector-normalize (3vector+ a b c))
	for area = (spherical-triangle-area a b c)
	do (funcall function center area)))
 

;;Test code for spherical integration with cusps
;;The idea is to pretend that the angular power density is 1/theta, where theta is the angle to the
;;nearest pole of the sphere.  Use this with the 1,1 burden loop that has poles in +/- z.
;;The "total power" is then 4 pi Si(pi/2) = 17.2255
;;Or use 1/sin theta, in which case 2 pi^2

(defun smooth-gravity-power-1 (a-amplitudes b-amplitudes omega &rest ignore)
  (declare (ignore a-amplitudes b-amplitudes ignore))
  (/ 1 (sqrt (+ (expt (3vector-x omega) 2) (expt (3vector-y omega) 2))))) ;1/sin theta

(defun angular-power-distribution-from-cusp-1 (&rest ignore)
  (declare (ignore ignore))
  1.0)

#| Check diamond for non-null edges
  (mirror-images
   (let* ((edge (diamond-a diamond))
	 (v (/ (3vector-length edge) (3vector-t edge))))		 ;Velocity of edge: should be 1
     (cond ((< v 0.6)
	    (error "Found ~S with ~A edge velocity ~F~%" diamond :a v))
	   ((< v 0.9)
	    (warn "Found ~S with ~A edge velocity ~F.  ~A-len ~S ~A-len ~S" diamond :a v
		  :a (3vector-length (diamond-a diamond)) :b (3vector-length (diamond-b diamond)))))))
|#

;;Version with debugging code, 5/16/16
(defun compute-diamond-end (diamond)
  (declare (optimize speed))
  (if (eq *era* :flat)
      (compute-diamond-end-flat diamond)
    (let* ((start (diamond-start diamond))
	   (left (diamond-left diamond))
	   (right (diamond-right diamond))
	   (c (conformal-Hubble-constant
	       (global-time (/ (+ (4vector-t left) (4vector-t right)) 2.0)))) ;expansion rate at center in global time
	   (p (4vector- left start))
	   (q (4vector- right start))
	   (plen (3vector-length p))	;Spatial length of vectors
	   (qlen (3vector-length q))
	   (pt (4vector-t p))	;Temporal length.  Might be different if vector is not null due to intersection
	   (qt (4vector-t q))
	   ;;Amount by which final time is less.  Compute using spatial lengths, giving smaller answer if different.
	   (shrinkage (* c (+ (* plen qlen) (3vector-dot p q))))
	   ;;Attempt to use temporal lengths
	   (newplen (- pt shrinkage))	;Length of p'
	   (newqlen (- qt shrinkage))	;Length of q'
	   (d (3vector- q p))				;Spatial distance d = q - p
	   (dlen (3vector-length d))
	   ;;We'd rather use the temporal length answer, so that the future edges will be null, but only
	   ;;if this does not decrease the theta angle.  When the edges are no, the velocity of the diamond is
	   ;;cos^2(theta/2).  If the edges are timelike, velocity will be less, but still we do not want to make
	   ;;these vectors more parallel.
	   (costheta (/ (+ (* plen plen) (* qlen qlen) (- (* dlen dlen)))
			2 plen qlen)) ;cos(theta) computed from past edges
	   (newcostheta (/ (+ (* newplen newplen) (* newqlen newqlen) (- (* dlen dlen)))
			   2 newplen newqlen))) ;cos(theta) computed from proposed future edges
      ;;If theta would increase we think again.  Numerical accuracy does not permit solving equations below
      ;;if the effect is too small, so we allow small increases in theta.
      (when (and (> newcostheta (+ costheta 1e-14)) ;Simple cases quickly
		 ;;The real trouble comes when we can't tell the difference between
		 ;;p q costheta and p q newcostheta by comparison with p^2 + q^2.
		 (> (/ (* (- newcostheta costheta) plen qlen) (+ (* plen plen) (* qlen qlen))) 1e-14))
	(format t "Reducing p' and q' because newcostheta = ~S when old = ~S~%" newcostheta costheta)
	(flet ((f (p q p2 q2)
		 (- (+ (* p p2) (* q q2)) (* (+ (* p q2) (* q p2)) costheta))))
	  (let* ((p0 (- plen shrinkage)) ;Future lengths computed from past spatial lengths
		 (q0 (- qlen shrinkage))
		 (dp (- pt plen))
		 (dq (- qt qlen))
		 (a (f dp dq dp dq))	;Solve quadratic a lambda^2 + 2 b lambda + c = 0.  a>0 by construction
		 (b (f dp dq p0 q0))
		 (c (- (f p0 q0 p0 q0) (expt dlen 2))) ;negative always because p0,q0 decreases c0
		 (lambda			       ;We want larger root of quadratic
		   (cond ((plusp c)		       ;Can happen by numerical error
			  0.0)			       ;Just do old calculation
			 ((minusp b) (/ (- (real-sqrt (- (expt b 2) (* a c))) b) a)) ;usual case (-b+sqrt{b^2-ac})/a
			 (t (- (/ c (+ (real-sqrt (- (expt b 2) (* a c))) b)))))))   ;more accuracy with -c/(b+sqrt{..})
	    (flet ((q (lambda) (+ (* (+ (* a lambda) (* 2 b)) lambda) c)))
	      (format t "Q(0) = ~S, Q(1) = ~S, Q(lambda) = ~S~%" (q 0) (q 1) (q lambda)))
	    (format t "costheta with p0,q0 = ~S~%"
		    (/ (+ (* p0 p0) (* q0 q0) (- (* dlen dlen)))
		       2 p0 q0))
	    (format t "abc ~S~%" (list a b c))
	    (cond ((> lambda (+ 1 1e-14))
		   (locally (declare (optimize (speed 1))) ;Avoid warnings about consing float
		     (error "Lambda = ~S > 1 in ~S" lambda 'compute-diamond-end)))
		  ((> lambda 1)		;Small errors from numerics are OK
		   (setq lambda 1.0))
		  ((< lambda -1e-14)
		   (locally (declare (optimize (speed 1))) ;Avoid warnings about consing float
		     (error "Lambda = ~S < 0 in ~S" lambda 'compute-diamond-end)))
		  ((< lambda 0)
		   (setq lambda 0.0)))
	    (setq newplen (+ p0 (* dp lambda)))
	    (setq newqlen (+ q0 (* dq lambda)))
#|	    (format t "Lambda  = ~S, newcostheta = ~S, old = ~S~%"
		    lambda
		    (/ (+ (* newplen newplen) (* newqlen newqlen) (- (* dlen dlen))) 2 newplen newqlen)
		    costheta) |#
	    )))
      (let* ((qparlen (/ (+ (* dlen dlen) (- (* newqlen newqlen) (* newplen newplen)))
			 2 dlen))		     ;Use law of cosines to compute length of component of q' along d
	     (qpar (3vector-scale d (/ qparlen dlen))) ;Component in direction parallel to d
	     (qperplen (/ (Heron2 dlen newqlen newplen diamond) dlen))) ;length of perpendicular from Heron's formula
	(declare (type 4vector start left right))
	(format t "plen = ~G, pt = ~G, qlen = ~G, qt = ~G, shrinkage = ~G~%" plen pt qlen qt shrinkage)
	(format t "newplen = ~G, newqlen = ~G, pt+newqlen = ~G, qt+neqplen = ~G~%"
		newplen newqlen (+ pt newqlen) (+ qt newplen))
	(assert (plusp newplen))
	(assert (plusp newqlen))
	(when (< (min newplen newqlen) (/ minimum-diamond-width 10))
	  (error "Trying to create too small diamond, p' = ~S, q' = ~S" newplen newqlen))
	(let* ((end
		(if (plusp qperplen)	;Nonzero parallel component
		    (let ((f (3vector- q (3vector-scale d (/ (3vector-dot d q) (* dlen dlen)))))) ;Part of q perp to d
		      (prog1 (3vector+ left qpar (3vector-normalize f qperplen))		  ;Add both components
			(deallocate 3vectors f)))
		  (3vector+ left qpar)))) ;No perpendicular component (static string)
	  (let ((result-plen (3vector-length (3vector- end right)))
		(result-qlen (3vector-length (3vector- end left))))
	    (unless (fudge= result-plen newplen (min 1e-7 (* newplen 0.01)))
	      (warn "Length of new P is ~G instead of desired ~G, q' = ~G " result-plen newplen newqlen))
	    (unless (fudge= result-qlen newqlen (min 1e-7 (* newqlen 0.01)))
	      (warn "Length of new Q is ~G instead of desired ~G, p' = ~G " result-qlen newqlen newplen))
	    (when (< (min result-plen result-qlen) (/ minimum-diamond-width 10))
	      (warn "Created too small diamond, p' = ~S, q' = ~S" result-plen result-qlen)))
	  ;;If calculation above using pt and qt succeeded, we can make both vector null to within numerical error.
	  ;;If not because that would make p or q longer, one vector will have to be timelike.
	  ;;The use of MAX here makes one vector null and the other possibly timelike.
	  (prog1 (3to4vector end (max (+ (4vector-t left) newqlen) (+ (4vector-t right) newplen)))
	    (deallocate 3vectors p q d )))))))

;;Give maximum harmonic where significant power could be present.  See radiation-bounds.tex
(defun smooth-gravity-max-harmonic (a-amplitudes b-amplitudes omega &key (tolerance 1e-6))
  (mirror-image-let* ((a-max2 (maximum-second-derivative a-amplitudes))
		      (a-hmin (- (closest-approach a-amplitudes omega) 1))
		      (a-factor (/ (* pi (expt a-hmin 2)) a-max2))) ;a must decline by e^{-factor*n}
    (let ((factor (+ a-factor b-factor))			;total power declines according to this
	  (c (* 8 pi))						;Could increase for I_x + I_y and I^2 + II*
	  (n 100))
;;      (print factor)
      ;;Power is given by C n^2 e^{-f n}.  Since f<<1, we're interested in n>>1, where the total power at n
      ;;and above is roughly C (n^2/f) e^{-f n}.  We want this to be less than T, so the limit is
      ;;given by n = (1/f) ln (n^2 C/(f t)).  We approximate this by iteration.
      (setq n (/ (log (/ (* n n c) factor tolerance)) factor))
      (setq n (/ (log (/ (* n n c) factor tolerance)) factor))
      (ceiling n))))


;;This is the old code that solves for evenly spaced f_i using Newton's method and calls regular FFT
(defun smooth-gravity-wave-no-nufft (amplitudes omega n)
  (setq n (expt 2 (ceiling (log n 2))))	       ;Round up to power of 2
  (multiple-value-bind (xprime-amplitudes yprime-amplitudes zprime-amplitudes z-amplitudes)
      (gravity-wave-basis amplitudes omega)
    (let* ((n2 (floor n 2))
	   (x-data (make-array n :element-type 'double-float)) ;s_x(f)
	   (y-data (make-array n :element-type 'double-float)) ;s_y(f)
	   (perp2 (make-array n2 :element-type 'double-float)) ;|I_perp|^2
	   (ixy (make-array n2 :element-type 'double-float)))  ;Im (I_x I_y*)
      (flet ((f (sigma)			;f(sigma) = sigma - a_z(sigma)
	       (- sigma (transform-amplitudes z-amplitudes sigma)))
	     (fprime (sigma)		;h = f' = 1 - a_z'
	       (let ((zprime (transform-amplitudes zprime-amplitudes sigma)))
		 (when (> zprime 1)
		   (error "a'_z = ~S > 1" zprime))
		 (- 1 zprime))))
	(declare (inline f fprime))
	;;We're trying to invert the function f(sigma) to find the values of sigma that give evenly spaced f values.
	;;f is monotonic and goes from 0 to L=1.
	(declare (optimize speed))
	(loop with tolerance = 1e-9
	      with sigma double-float = 0.0
	      with step = (/ 1 (double-float n))
	      initially (unless (< tolerance (/ step 4))
			  (locally (declare (sb-ext:muffle-conditions sb-ext:compiler-note))
			    (warn "Tolerance = ~E, not ~:[~;much ~]less than step size ~E"
				  tolerance (< tolerance step) step)))
	      for last-sigma double-float = sigma
	      for i from 0 below n
	      with ft double-float = 0.0      ;Actual f(sigma) from last time
	      for f double-float = (* i step)  ;We need to find the sigma that gives this f
	      ;;Newton's method.  SIGMA = guess; F = desired result; FT = f(sigma).
	      ;;Always take one step, even if initial guess is within tolerance, to get better solution
	      do (loop for count from 1
		       with new double-float = 0.0
		       with new-ft double-float = 0.0
		       do (setq new (max last-sigma		  ;f nondecreasing, so it can't be less than this
					 (min 1.0		  ;don't overshoot
					      (+ sigma		  ;current guess
						 (/ (- f ft) (fprime sigma))))) ;Newton step
				new-ft (f new))					;Try new
;;		       do (format t "f = ~S, sigma = ~S, new = ~S, new-ft = ~S~%" f sigma new new-ft)
		       do (loop for backoff from 1
				while (> (abs (- new-ft f)) (abs (- ft f))) ;Worse?
				do (setq new (+ sigma (/ (- new sigma) 2))  ;back off
					 new-ft (f new))
				when (> backoff 10)
				do (if (< (abs (- ft f)) tolerance) ;If initial guess good enough, don't worry
				       (return nil)		    ;Exit loop, don't update
				     (error "Failed to find any improvement in Newton direction"))
				finally (setq sigma new ft new-ft)) ;Found improvement: take step.
		       when (< (abs (- ft f)) tolerance) return t ;Done
		       when (> count 10) do (error "Newton's method failed to converge after ~D iterations" count))
	      ;;	    (print sigma)
	      ;;Instal s_x and s_y for this f
	      (setf (aref x-data i) (/ (transform-amplitudes xprime-amplitudes sigma)		      ;g = a'_x
				       (fprime sigma))						      ;h = f'
		    (aref y-data i) (/ (transform-amplitudes yprime-amplitudes sigma) (fprime sigma)))) ;Same for y
	;;Now each DATA array has s(f) for f evenly spaced from 0 below 1
	(realft x-data n2)		;Transform s into I
	(realft y-data n2)
	;;divide each array by N to agree with our normalization
	(dotimes (index n)
	  (setf (aref x-data index) (/ (aref x-data index) n)
		(aref y-data index) (/ (aref y-data index) n)))
	;;Combine them into results.
	(setf (aref perp2 0) 0.0	;Unused slots
	      (aref ixy 0) 0.0)
	(loop for j from 1 below n2
	      for jj = (* 2 j)
	      do (setf (aref perp2 j)
		       (+ (expt (aref x-data jj) 2) (expt (aref x-data (1+ jj)) 2) ;|I_x|^2
			  (expt (aref y-data jj) 2) (expt (aref y-data (1+ jj)) 2)) ;|I_y|^2
		       (aref ixy j)
		       (- (* (aref x-data (1+ jj)) (aref y-data jj))  ;Im (I_x I_y^*) = Im I_x Re I_y ...
			  (* (aref x-data jj) (aref y-data (1+ jj)))))) ;- Re I_x Im I_y
	(values perp2 ixy)))))

(defun debug-cusp-wedge-spectrum (&rest args)
  (let ((old (apply #'old-cusp-wedge-spectrum args))
	(new (apply #'cusp-wedge-spectrum args)))
    (format t "~S:~%Old ~S New ~S, difference ~S~%" args old new (/ (- old new) old))
    new))
	

(defun old-cusp-wedge-spectrum (a q1 q2 theta1 theta2 plusp)
  (declare (double-float a q1 q2 theta1 theta2))
  (when (< a 1) (setq a (/ 1 a)))	;Fold to >1.
  ;;We're trying to integrate (theta_max - theta_min) h(a,z) dz
  (let* ((sa (sqrt a))
	 (z0 (* q1 (expt theta1 3)))	;Minimum possible z.  From here to z1, theta_min = theta_1
	 (z1 (* q2 (expt theta1 3)))	;Above here, theta_min = (z/q2)^(1/3).
	 (z2 (* q1 (expt theta2 3)))	;Below here, theta_max = (z/q1)^(1/3)
	 (z3 (* q2 (expt theta2 3)))	;Maximum possible z.  From x2 to here, theta_max = theta_2
	 (zmax (/ 100.0 sa)))		;If z larger than this, zbig > 100, so h-body would give zero anyway
;;    (format t "Z = ~S~%" (list z0 z1 z2 z3))
    (macrolet
	;;Do integral from zstart to zend.  If min-uses-z set, the lower limit of theta integration is (z/q2)^(1/3),
	;;if not, theta1.  If max-uses-z set, the upper limit of theta integration is (z/q1)^(1/3), if not theta2
	((do-integrate (zstart zend min-uses-z max-uses-z)
		       `(if (or (< zmax ,zstart) ;Integrand vanishes over entire range of integration
				(= ,zstart ,zend)) ;No range of integration, e.g., theta1 = 0
			    0.0
			  (let ((result
				 (integrate #'(lambda (z)
				   (declare (double-float z))
				   (locally (declare (optimize speed))
				     (* (- ,(if max-uses-z 
						;;If we use the rational 1/3,  the compiler doesn't know the result is real.
						`(expt (the (double-float 0.0 *) (/ z q1)) (/ 1.0 3.0))
					      `theta2)
					   ,(if min-uses-z
						`(expt (the (double-float 0.0 *) (/ z q2)) (/ 1.0 3.0))
					      `theta1))
					(h-body z sa plusp))))
				     ,zstart (min zmax ,zend) ;Integrand vanishes by zmax, so never go beyond that
				     )))
;;			    (format t "~S...~S: ~S~%" ,zstart ,zend result)
			    result))))
      (if (< z1 z2)			;Intervals in order?
	  (+ (do-integrate z0 z1 nil t)
	     (do-integrate z1 z2 t t)	;Center interval is between two computed limits
	     (do-integrate z2 z3 t nil))
	(+ (do-integrate z0 z2 nil t)
	   (do-integrate z2 z1 nil nil)	;No, center interval is from theta1 to theta2
	   (do-integrate z1 z3 t nil))))))
	      
(defun test-do-cusp-triangle-spectrum-1 (cusp-info first second)
  (mirror-image-let* ((bin-size 2)
		      (cusp (smooth-cusp-info-direction cusp-info))
		      (a-pp (smooth-cusp-info-a-pp cusp-info))
		      (a-pp-length (3vector-length a-pp)) ;Separate a'' and b'' into length
		      (a-pp-1 (3vector-normalize a-pp))   ;and unit vector
		      (first-phi-a (- (azimuthal-angle first cusp a-pp-1)))
		      (position (spherical-interpolation first second 0.5))
		      (phi (spherical-triangle-angle cusp first position)) ;Azimuthal angle of given position
		      (theta (spherical-angle cusp position))
		      (chi (spherical-triangle-angle position first cusp))
		      (phi-a (- first-phi-a phi)) ;phi+/-
		      (f-a (/ (expt (abs (sin phi-a)) 3) 6 a-pp-length)))
    (values (loop for bin from 0 below 40
		  for omega1 = (* 4 pi (- (expt bin-size bin) 0.5)) ;cut between harmonics
		  for omega2 = (* 4 pi (- (expt bin-size (1+ bin)) 0.5))
		  sum (let* ((a (/ f-b f-a))
			     (sff (sqrt (* f-a f-b))))
			(* (/ 48 (expt pi 2) (sqrt (abs (* a-pp-length b-pp-length (sin phi-a) (sin phi-b)))))
			   (/ (sin chi) (sin theta))
			   (cusp-wedge-spectrum a (* sff omega1) (* sff omega2)
						0.0 theta (plusp (* (sin phi-a) (sin phi-b)))))))
	      (* (sin chi)		 ;See notes
		 (/ theta (sin theta)) ;This has no effect at first order in theta, but is more accurate for testing
		 (angular-power-distribution-from-cusp-1 a-pp-length b-pp-length ;theta*dP/dOmega, all n
							 phi-a phi-b)))))

;;Debugging code for do-cusp-triangle-spectrum-1
(let ((old (reduce #'+ data)))
  ...
  (format t "Total ~S, should be ~S~%" (- (reduce #'+ data) old)
	  (cusp-triangle-integral-1 cusp-info first second (1- (expt bin-size start-bin)))
	  )
  )


;;With graphing
(defun do-cusp-triangle-spectrum-1 (cusp-info first second weight data bin-size &optional (start-bin 0))
  (format t "C") (force-output)
  (let ((cusp (smooth-cusp-info-direction cusp-info)))
    (when (spherical-triangle-degenerate-p cusp first second)
      (return-from do-cusp-triangle-spectrum-1 0.0))
    (mirror-image-let* ((a-pp (smooth-cusp-info-a-pp cusp-info))
			(a-pp-length (3vector-length a-pp)) ;Separate a'' and b'' into length
			(a-pp-1 (3vector-normalize a-pp))   ;and unit vector
			;;first-phi-a is phi- when observation point at first, first-phi-b is phi+
			(first-phi-a (- (azimuthal-angle first cusp a-pp-1)))
			(travel (spherical-angle first second))) ;Distance to be integrated
      (loop for bin from start-bin below (length data)
	    for omega1 = (if (zerop bin) 0.0 (* 4 pi (- (expt bin-size bin) 0.5))) ;cut between harmonics
	    for omega2 = (* 4 pi (- (expt bin-size (1+ bin)) 0.5))
	    do
	    (format t "Bin ~D~%" bin)
	    (let ((table (make-array 1000 :adjustable t :fill-pointer 0)))
	      (unwind-protect
	       (incf (aref data bin)
		  (* travel weight
		     (integrate
		      #'(lambda (x)	;Fraction of the way from first toward second along great circle connecting them
			  (cusp-triangle-spectrum-2 x cusp first second a-pp-length b-pp-length
						    first-phi-a first-phi-b omega1 omega2 table))
		      0.0 1.0)))
	      (gnuplot 2 (length table)
		       #'(lambda (plot point)
			   (if (eq point :title)
			       (format nil "start-bin = ~D, ~A" start-bin (nth plot '("direct" "cached")))
			     (let ((data (aref table point)))
			       (values (first data) (nth (1+ plot) data)))))
		       :epsf (format nil "cusp-comparison-~D.ps" bin)
		       :solid t :color t))
	      )))))


(defun cusp-triangle-spectrum-2 (x cusp first second a-pp-length b-pp-length
				   first-phi-a first-phi-b omega1 omega2 table)
  (mirror-image-let*
      ((position (spherical-interpolation first second x))
       (phi (spherical-triangle-angle cusp first position)) ;Azimuthal angle of given position
       (theta (spherical-angle cusp position))
       (chi (if (> x 0.5)		;Get angle at position
		(spherical-triangle-angle position first cusp)
	      ;;If x is very small, the above will try to get the angle when one side is tiny, so 
	      ;;instead compute via supplementary angle
	      (- pi (spherical-triangle-angle position second cusp))))
       (phi-a (- first-phi-a phi))	;phi+/-
       (f-a (/ (expt (abs (sin phi-a)) 3) 6 a-pp-length)))
    ;;			    (break "x = ~S phi- = ~S, phi+ = ~S, theta = ~S" x phi-a phi-b theta)
    (let* ((sff (sqrt (* f-a f-b)))
	   (a (/ f-b f-a)))
      (* (/ 48 (expt pi 2) (sqrt (abs (* a-pp-length b-pp-length (sin phi-a) (sin phi-b)))))
	 ;;See notes.  We are integrating dx but we need dphi = sin xi/sin theta dx
	 (/ (sin chi) (sin theta))
	 ;;			(cusp-wedge-spectrum-1 a (* sff omega1) (* sff omega2) ;q1, q2
	 ;; theta (plusp (* (sin phi-a) (sin phi-b))))
	 (let ((new
		(cusp-wedge-spectrum a (* sff omega1) (* sff omega2) ;q1, q2
				     0.0 theta (plusp (* (sin phi-a) (sin phi-b)))))
	       (old
		(old-cusp-wedge-spectrum a (* sff omega1) (* sff omega2) ;q1, q2
					 0.0 theta (plusp (* (sin phi-a) (sin phi-b))))))
	   (vector-push-extend (list x old new) table)
#|	   (when (> (- new old) 0.002)	
	     (break "~S" (list x cusp first second a-pp-length b-pp-length
			       first-phi-a first-phi-b omega1 omega2 table)
		    a (* sff omega1) (* sff omega2) theta (plusp (* (sin phi-a) (sin phi-b)))
		    old new))|#
	   new)))))

;;Debugging code for past-future-crossing
  (format t "~&Obs: ~S, Source: ~S future-p ~S~%" observer-diamond source-diamond future-p)
  (flet ((info (x)
	       (let ((observer (4vector+ (diamond-center observer-diamond) (4vector-scale observer-vector (/ x 2)))))
		 (format t "Start ~S, Left ~S, Right ~S, End ~S ~%"
			 (4vector-squared-distance-spacelike observer (diamond-start source-diamond))
			 (4vector-squared-distance-spacelike observer (diamond-left source-diamond))
			 (4vector-squared-distance-spacelike observer (diamond-right source-diamond))
			 (4vector-squared-distance-spacelike observer (diamond-end source-diamond))))))
    (format t "Spacelike squared intervals from min-x = ~S~%" min-x)
    (info min-x)
    (format t "Spacelike squared intervals from max-x = ~S~%" max-x)
    (info max-x))

;;Resources using linked list and atomic-push/pop
;;That is much easier than a lock-free array-based system, but it's not much use because
;;of needing to create and GC the cells of the lists.
(defstruct (resource
	    (:constructor construct-resource)
	    (:print-object print-resource))
  (name "anonymous")
  (constructor #'error :type function)	;Function of no arguments to create object
  (objects nil)			;Head of linked list
  (constructed 0 :type (unsigned-byte 64)) ;Number of objects created (type needed for atomic-incf)
  (allocated 0 :type (unsigned-byte 64)))  ;Number of objects given out

(defun make-resource (&key name constructor max)
  (declare (ignore max))		;Not used for linked list version
  (construct-resource :name name :constructor constructor))

(defun print-resource (resource stream)
  (print-unreadable-object (resource stream :identity t)
    (format stream "RESOURCE ~A storing ~D" (resource-name resource) (length (resource-objects resource)))))

;;Do or don't monitor.  Decide at compile time
(defmacro monitoring-resource-allocation (&body body)
;;  `(without-compiler-notes ,@body)	;Don't complain about optimization
  (declare (ignore body))
  )

;;Allocate an object from the resource.  Create one if not available.
;;We lock the resource when manipulating it, but not when calling the constructor.
(defun allocate (resource)
  (declare (type resource resource)
	   (optimize speed))
  (monitoring-resource-allocation (atomic-incf (resource-allocated resource)))
  (or (and (not *threads*) (atomic-pop (resource-objects resource))) ;Allocate from resource if possible
      (progn (monitoring-resource-allocation (atomic-incf (resource-constructed resource)))
	     (funcall (resource-constructor resource)))))

;;Return object to resource.  Do nothing if max number are already stored.
(defun deallocate-resource-object (resource object)
  (declare (type resource resource)
	   (optimize speed))
    ;;  (loop for index below (resource-pointer resource)
    ;;	when (eq object (aref (resource-objects resource) index))
    ;;	do (error "~S is already in ~S" object resource))
;;  (unless *threads*
    (atomic-push object (resource-objects resource))
    )

;;Return object or objects to resource
(defmacro deallocate (resource &rest objects)
  `(progn
     ,@(loop for object in objects collect `(deallocate-resource-object ,resource ,object))))

;;Reset counts, forget objects
(defun reset-resource (resource)
  (setf (resource-objects resource) nil
	(resource-constructed resource) 0
	(resource-allocated resource) 0))    

;;Code for finding length "improperly" dumped in loops that were not recognized at the time, or, conversely, length
;;considered to be in loops that later rejoined


In definitions.lisp:

(defvar *previous-dump-length*)		;Length string written in previous dump for analysis of improper dumping

(defvar *improper-dump-length* 0)	;length of diamonds that were dumped but later found to belong to loops


In defstruct diamond:

  (a-dump-time nil)			;Time at which a diamond with this a was dumped

(defun return-diamond (diamond)
  (setf (diamond-minima diamond) nil
	(diamond-maxima diamond) nil
	(diamond-pending-intersections diamond) nil
	(diamond-packed diamond) 0
	(diamond-tag diamond) nil
	(diamond-start diamond) nil
	(diamond-end diamond) nil
	(diamond-a-dump-time diamond) nil)
  ...)

(defun advance-diamond-1 (west east predecessor)
  (multiple-value-bind (tag count engulfp inertp deletep) (handle-loop-tags west east predecessor)
    (when deletep			;Delete the string?  No new diamond
      (report-progress "x")
      (record-loop predecessor east) ;write that this loop has been deleted
      (incf *loop-counter*)
      (setf (diamond-nw east) :deleted ;"Install" deleted diamond
	    (diamond-ne west) :deleted))
    ;;Common code: Update tag on engulfment.  In deletion case, must have recorded loop first.
    (when engulfp		;Engulfment?  Update tag
      (setf (tag-last-position tag) (globalize-position (diamond-left east)))) ;Position of engulfment
    (unless deletep			;Normal advancement
      (report-progress ".")		;Normal advancement
      (let ((new (make-diamond :start (diamond-left east)
			       :left  (diamond-end west)
			       :right (diamond-end east)
			       :sw west 
			       :se east
			       :tag tag
			       :a-kink-created (diamond-a-kink-created west)
			       :b-kink-created (diamond-b-kink-created east)
			       :countup count
			       :inertp inertp
			       ;;If this diamonds eligible for dumping, keep track of when its a was last dumped
			       :a-dump-time (and (zerop count) (diamond-a-dump-time west)))))
	(setf (diamond-nw east) new
	      (diamond-ne west) new
	      (diamond-se west) nil
	      (diamond-sw east) nil)
	(setf (diamond-end new) (compute-diamond-end new))
	(handle-new-diamond new :predecessor predecessor)
	new))))

(defun handle-loop-tags (west east predecessor)
  (mirror-image-let ((west-tag (diamond-tag west)))
    (cond ((eq west-tag east-tag)		;Same tag to both sides?
	   (cond ((eq west-tag (diamond-tag predecessor)) ;Predecessor same also?
		  (mirror-image-let ((west-count (diamond-countup west)))
		    ;;If one count larger, pass on
		    (cond ((> west-count east-count) (values west-tag west-count nil (diamond-inertp west)))
			  ((> east-count west-count) ;Propagating from east
			   (when (and (= east-count 1)    ;This a is entering into an undumpable diamond
				      (diamond-a-dump-time west)
				      (> (diamond-a-dump-time west) ;But it was dumped after it was already a loop
					 (4vector-t (tag-created-position east-tag))))
			     (incf *improper-dump-length* (* 2 (4vector-t (diamond-a west)))))
			   (values east-tag east-count nil (diamond-inertp east)))
			  ((= west-count (diamond-countup predecessor)) ;All 3 same
			   (values east-tag east-count nil (diamond-inertp east))) ;Pass on everything
			  (t		;East and west count are the same, but predecessor not
			   (assert (= (1- east-count) (diamond-countup predecessor))) ;Sanity check
			   (handle-loop-tags-engulf west east east-tag west-count)))))
		 (t			;East and west have same tag, but predecessor is different: first engulfment
		  (assert (and (zerop (diamond-countup west)) (zerop (diamond-countup east)))) ;Sanity check
		  (handle-first-engulfment east east-tag))))
	  ((tag-later-p west-tag east-tag) ;Different tags to east and west.  Return later time one.  Not inert.
	   (values west-tag 0))
	  (t (values east-tag 0)))))

(defun dump-string-1 ()
  (let ((*dump-length* 0.0)
	(*dump-total-velocity* 0.0)
	(*dump-count* 0))
    (map-string-paths #'write-open-string #'write-string-loop)
    (report-progress "total length ~$:" *dump-length*)
    (when *previous-dump-length*
      (format t "~&Dump time ~S: Improper length found since last dump: ~S.  Length dumped then ~S.  Improper fraction ~S.~%"
	      *dump-time* *improper-dump-length* *previous-dump-length*
	    (and (plusp *previous-dump-length*) (/ *improper-dump-length* *previous-dump-length*))))
    (setq *previous-dump-length* *dump-length*
	  *improper-dump-length* 0.0)
    (write-string-length *dump-time* *dump-length* *dump-total-velocity*)))

(defun account-diamond-transmitted (destination diamond start-junction end-junction)
  (when (= destination dump-destination) ;If dumping, keep track of length dumped and average velocity
    (let ((start-a			;Find valid part of diamond
	   (cond ((or (null start-junction) ;Starts at left of diamond
		      (eq start-junction :deleted) ;No previous diamond: still start at left
		      (eq start-junction :BH)) ; Previous diamond is a BH: still start at left
		  (find-left-edge-position diamond (local-time *dump-time*))) ;Returns values A, B
		 ((vv-junction-p start-junction) ;VV-junctions are at the left corner
		  1.0)
		 (t			;Starts with real junction: use its coordinates
		  (rejoining-junction-a start-junction))))
	  (end-a
	   (cond ((or (null end-junction) ;Ends at right of diamond
		      (eq end-junction :deleted) ;No next diamond: still ends at right
		      (eq end-junction :BH)) ; Next diamond is a BH: still ends at right
		  (find-right-edge-position diamond (local-time *dump-time*))) ;Returns values A, B
		 ((vv-junction-p end-junction) ;VV-junctions are at the right corner
		  0.0)
		 (t			;Ends with real junction: use its coordinates
		  (rejoining-junction-a end-junction)))))
      ;;Account length, except if this is part of an excluded loop
      (when (or (null *dump-length-excludes-loops*) (zerop (diamond-countup diamond)))
	;;Compute length in flat space approx.  See old-notes.text
	(let ((length (* 2 (- start-a end-a) (4vector-t (diamond-p diamond))))
	      ;;Compute velocity:  v = (unit p + unit q)/2.  Normalize each to 1/2, then add
	      (v (3vector+ (3vector-normalize (diamond-p diamond) 0.5)
			   (3vector-normalize (diamond-q diamond) 0.5))))
	  (incf *dump-length* length)
	  (incf *dump-total-velocity* (* (3vector-dot v v) length)) ;We're integrating v^2 dl
	  (setf (diamond-a-dump-time diamond) *dump-time*)))	    ;Account dumped in case loop
      (incf *dump-count*)		;
      )))


In simulate-1
	   (*previous-dump-length* nil)

End of handle-loop-tags:

	  ((tag-later-p west-tag east-tag) ;Different tags to east and west.  Return later time one.  Not inert.
	   (check-superseding-tag-west east) ;Check for energy in loop that should have been in long strings
	   (values west-tag 0))
	  (t
	   (check-superseding-tag-east west)
	   (values east-tag 0)))))

(mirror-images
;;Tag from west is superseding tag from east.  But if east has countup > 0, some energy here was
;;already considered to be in the loops, where's now we see it is really in long strings. 
(defun check-superseding-tag-west (east)
  (when (plusp (diamond-countup east))
    ;;Misplaced energy.  Don't multiply t component by 2 because this will happen in both directions
    (let ((misplaced (4vector-t (diamond-b east))))
;;      (format t "~&Diamond ~S with countup ~D sees a new tag.  Misplaced energy ~S"
;;	      east (diamond-countup east) misplaced)
      (incf *improper-dump-length* misplaced)
      )))
)

;;This is the version before I removed momenta and various other options.
(defun loops-graph (directories &rest gnuplot-keys
		    &key (t-bins 12) (x-bins 40) t-min t-max (x-min 1e-8) (x-max 1.0) pre-x-min (p-min 0.0) (p-max :infinity)
		    (integrated nil)	;if t, read sum-loops.prebin and plot n(x,t) instead of f(x)
		    (scaling :default)	;If NIL, use l instead of t
		    (physical :default)	;If NIL, use conformal length
		    errorbar-split	;Compute error bars by splitting
		    errorbars		;Compute error bars using multiple runs
		    title styles
		    loglog
		    xlabel ylabel
		    3d-p-bins 	        ;unless nil, make a p-x surface plot for each time-bin
		    2d-p-bins		;use to make a 2d plot of  p f(p)
		    (contours 10)	;using this many contours
		    normalize		;if set normalize integral of x^x-power p^p-power x f(x,p)dxdp to unity in each time bin
		    (x-power 1)	;plot the distribution x^x-power p^p-power f(x,p) dx dp   default is 1 and 0 for power going into loops.
		    (x-shift 0.0) ; add x-shift to x before taking to x-power.  Is equal to 1/2 Gamma G mu in radiation era.
		    (p-power 0)
		    (v-power 0)		;v-power = -1 turns one p into gamma-factor
		    x-spread		;If set, use different x values to spread errorbars
		    subtract-coef		;coefficients for function to subtract from data
		    split-power	;If set, split up power in last graph around leftmost local minimum point or given x bin
		    early-loops		   ;It set, directory from which to include loops at times earlier than t-min
		    ;;After using :early-loops, you should combine the prebin files and then rename the result.
		    &allow-other-keys)
  (unless (listp directories) 
    (setq directories (list directories)))
  (setq directories (loop for directory in directories
			  collect (merge-pathnames directory batch-root-directory))) 
 (let (3d-data data totals info)
    (setq info (with-open-file (stream (format nil "~A/prebin-info.lisp" (first directories)) :direction :input)
		 (let ((*read-default-float-format* 'double-float))
		   (read stream))))
    (loop for directory in (cdr directories)
	  unless (equalp info (with-open-file (stream (format nil "~A/prebin-info.lisp" directory) :direction :input)
				(read stream)))
	  do (error "~%All directories must have been prebinned the same way"))
    (when t-min (error "Specifying :t-min with prebinned data is not implemented"))
    (when t-max (error "Specifying :t-max with prebinned data is not implemented"))
    (when errorbar-split (error "Specifying :errorbar-split with prebinned data is not implemented"))
    (unless (eq physical :default)
      (error "Specifying :physical with prebinned data is not implemented"))
    (when (eq scaling :default) (setq scaling (prebin-info-scaling info)))
    (setq pre-x-min (prebin-info-x-min info)
	  t-min (prebin-info-t-min info)
	  errorbar-split (prebin-info-errorbar-split info))
    (let* ((*era* (prebin-info-era info))
	   (p-prebins (prebin-info-p-bins info))
	   (p-merge (/ p-prebins (or 3d-p-bins 2d-p-bins 1)))
	   (x-prebins (prebin-info-x-bins info))
	   (pre-x-min (prebin-info-x-min info))
	   (t-prebins (prebin-info-t-bins info))
	   (x-prebin-size (prebin-info-x-bin-size info))
	   (pre-x-max (* pre-x-min (exp (* x-prebins x-prebin-size))))
	   (x-merge (/ x-prebins x-bins)) ;Number of bins to combine into one
	   (x-bin-size (* x-prebin-size x-merge))
	   (t-prebin-size (prebin-info-t-bin-size info))
	   (t-measure (if integrated :dirac :riemann)) ;don't combine t-"bins" if time data has already been integrated 
	   (t-merge (/ t-prebins t-bins))
	   (t-bin-size (* t-prebin-size t-merge))
	   (pre-p-min (prebin-info-p-min info))
	   (pre-p-max (prebin-info-p-max info))
	   (p-prebin-size (/ (log (/ pre-p-max pre-p-min)) p-prebins))
	   (p-bin-size (* p-prebin-size p-merge))
	   (x-min-bin (min (- x-prebins 1) ;at least one bin included.  This is for 2d pf(p) plotsto
			   (max 0 (round (* x-prebins (/ (log (/ (max pre-x-min x-min) pre-x-min))
							 (log (/ pre-x-max pre-x-min))))))))
	   (x-max-bin (max 0 (min (1- x-prebins) 
				  (1- (round (* x-prebins (/ (log (/ (min pre-x-max x-max) pre-x-min))
							     (log (/ pre-x-max pre-x-min))))))))) ;at least one bin included
	   (p-min-bin (min (- p-prebins 1) ;at least one bin included  This is for 2d x f(x) plots
			   (max 0 (round (* p-prebins (/ (log (/ (max pre-p-min p-min) pre-p-min))
							 (log (/ pre-p-max pre-p-min))))))))
	   (p-max-bin (if (eq p-max :infinity) (1- p-prebins) 
			(max 0 (min (1- p-prebins) 
				    (1- (round (* p-prebins (/ (log (/ (min pre-p-max p-max) pre-p-min))
							       (log (/ pre-p-max pre-p-min)))))))))) ;at least one bin included
	   (splits (cond (errorbars	;Inter-run variation?
			  (unless (= errorbar-split 1)
			    (error "Can't compute error bars using both methods"))
			  (length directories))
			 (errorbar-split
			  (expt errorbar-split 3)) ;No, use splits if any
			 (t 1))))
      (unless (or (null p-merge) (integerp p-merge))
	(error "chosen p-bins = ~D, which does not evenly divide the ~D bins in the prebin file" (or 3d-p-bins 2d-p-bins) p-prebins))
      (unless (integerp x-merge)
	(error "x-bins = ~D, which does not evenly divide the ~D bins in the prebin file" x-bins x-prebins))
      (unless (integerp t-merge)
	(error "t-bins = ~D, which does not evenly divide the ~D bins in the prebin file" t-bins t-prebins))
      ;;Read and combine prebinned data
      (format t "~&Reading prebinned data...")
      (setq data (make-array (list (if errorbars (length directories) (expt errorbar-split 3)) 
				   (if integrated (1+ t-bins) t-bins) 
				   (or 2d-p-bins
				       (if x-spread (1+ x-bins) x-bins))) ;If spreading, need extra bin at end
			     :element-type 'double-float :initial-element 0.0))
      (when early-loops			;Put early loop data in array
	(when (or 2d-p-bins 3d-p-bins  errorbars normalize (/= errorbar-split 1))
	  (error "Only the simplest settings are compatible with :EARLY-LOOPS"))
	(include-early-loops early-loops data info t-prebins t-merge
			     x-prebins x-merge pre-x-min x-prebin-size x-power p-merge p-prebins p-bin-size))
      (if 2d-p-bins (format t "~%Using    ~D <= x-bin <= ~D   with x-bin from 0 below ~D" x-min-bin x-max-bin x-prebins)
	(format t "~%Using    ~D <= p-bin <= ~D   with p-bin from 0 below ~D" p-min-bin p-max-bin p-prebins))
      (setq totals (make-array (list (if errorbars (length directories) (expt errorbar-split 3)) 
				     (if integrated (1+ t-bins) t-bins))
			       :element-type 'double-float :initial-element 0.0))
      (if 3d-p-bins (setq 3d-data (loop for t-bin below (if integrated (1+ t-bins) t-bins)
					collect (make-array (list x-bins 3d-p-bins)
							    :element-type 'double-float :initial-element 0.0))))
      (loop for directory in directories
	    for directory-number from 0
	    as f-file = (loop-prebin-file directory)
	    as n-file = (sum-loop-prebin-file directory)
	    do
	    (with-open-file (stream (if integrated n-file f-file) :element-type '(unsigned-byte 32) :if-does-not-exist nil)
	      (cond (stream
		     (dotimes (split (expt errorbar-split 3))
		       (dotimes (t-bin (if integrated (1+ t-prebins) t-prebins)) ;Average values into larger bins using t-measure
			 (dotimes (x-bin x-prebins)
			   (dotimes (p-bin p-prebins)
			     (let* ((new-t-bin (floor t-bin t-merge))
				    (new-x-bin (floor (+ x-bin (if x-spread (mod (* new-t-bin x-spread) t-bins) 0))
						      x-merge))
				    (x (* pre-x-min (exp (* x-bin x-prebin-size)))) ;also used for integrating  x^n f(x) dx 
				    (p (* pre-p-min (exp (* p-bin p-prebin-size))))
				    (new-p-bin (if p-merge (floor p-bin p-merge)))
				    (sample (if errorbars directory-number split))
				    (integrand (read-single-double stream))
				    (p-measure (if 2d-p-bins (if (<= x-min-bin x-bin x-max-bin) 1.0 0.0)
						 (if (<= p-min-bin p-bin p-max-bin) 1.0 0.0)))
				    (xt-measure (/ (cond ((eq t-measure :riemann) ;Riemann measure
							  (/ 1.0 t-merge))
							 ((= t-bin (* new-t-bin t-merge)) ;Dirac measure
							  1.0)
							 (t ;Dirac measure
							  0.0))
 						   p-merge x-merge (length directories))))
			       (when 3d-data (incf (aref (nth new-t-bin 3d-data) new-x-bin new-p-bin) 
						   (* (/ (expt (+ x x-shift) x-power)
							 x) ;x-power is default = 1    1.5 gives radiation-era buildup. divide by x due to binning xf, not f
						      (expt p p-power) ;p-power default is 0
						      (expt (/ p (sqrt (1+ (expt p 2.0)))) v-power)
						      integrand 
						      xt-measure)))
			       (incf (aref totals sample new-t-bin) ;total power in time bin from all runs
				     (* (/ (expt (+ x x-shift) x-power)
					   x)
					(expt p p-power)
					(expt (/ p (sqrt (1+ (expt p 2.0)))) v-power)
					integrand 
					xt-measure 
					(length directories) 
					p-bin-size 
					x-bin-size))
			       (incf (aref data sample new-t-bin (if 2d-p-bins new-p-bin new-x-bin))
				     (* (/ (expt (+ x x-shift) x-power)
					   x)
					(expt p p-power)
					(expt (/ p (sqrt (1+ (expt p 2.0)))) v-power)
					integrand 
					xt-measure 
					(if 2d-p-bins x-bin-size p-bin-size)
					p-measure))))))))
		    (t
		     (error "There's no combined prebin file ~A.  Make one first with ~S"
			    (if integrated n-file f-file) 'combine-prebin-files)))))
      (loop for t-bin below t-bins	;print total power in prebinned data
	    for totals-data = (loop for i below (array-dimension totals 0) collect (aref totals i t-bin))
	    do (multiple-value-bind (mean sigma) (compute-mean-sigma totals-data)
		 (format t "~%time bin ~D: total power = ~D +/- ~D" t-bin mean sigma)))
      (flet ((central-x (x-bin &optional plot)
			(* pre-x-min (exp (* (+ (- x-bin (if x-spread (/ plot x-merge) 0)) ;Bins were displaced
						0.5) ;Central x value
					     x-bin-size))))
	     (central-p (p-bin &optional plot)
			(* pre-p-min (exp (* (+ (- p-bin (if x-spread (/ plot p-merge) 0)) ;Bins were displaced
						0.5) ;Central p value
					     p-bin-size)))))
	    (if 3d-p-bins
		(loop for t-bin from (- t-bins 1) to (- t-bins 1) ;from 0 to (- t-bins 1) ;Produce 3d plot for last time-bin only?  or one plot for each time bin?
		      do (apply #'gnuplot
				1
				(* x-bins (1+ 3d-p-bins))
				#'(lambda (plot point)
				    (declare (ignore plot))
				    (unless (eq point :title)
				      (multiple-value-bind (x y)
					  (floor point (1+ 3d-p-bins))
					(unless (= y 3d-p-bins) ;NIL to break at end of each line
					  (values-list (list (central-x x) 
							     (central-p y) 
							     (aref (nth t-bin 3d-data) x y)))))))
				:styles :pm3d
				:prelude (format nil "set xlabel offset 0,4~%set ylabel offset -10,0~%
set termoption enhanced~%set contour~%unset surface~%set cntrparam levels ~D~%set view 0, 0,1.5,1~%
unset key~%unset colorbox~%unset ztics~%" contours)
				:3d t
				:logscale '(:x :y)
				:xlabel (or xlabel "{/Times-Italic x}")
				:ylabel (or ylabel "{/Times-Italic p}")
				:title (or title
					   (format nil "{/Times-Italic x^2 p f(x,p)}  for time ~5F to ~5F" 
						   (* t-min (exp (* t-bin t-bin-size)))
						   (* t-min (exp (* (1+ t-bin) t-bin-size)))))
				gnuplot-keys)
		      do (sleep 1))
	      (multiple-value-bind (values sigma) (compute-loops-sigma data (if normalize totals nil))
		(when split-power
		  (let ((min-bin 
			 (if (numberp split-power) split-power
			   (loop for bin from 3 below x-bins ;don't count fictitious first bin
				 when (and (< (aref values (1- t-bins) bin) (aref values (1- t-bins) (1- bin)))
					   (< (aref values (1- t-bins) bin) (aref values (1- t-bins) (1+ bin))))
				 return bin))))
		    (format t "~&Splitting at x = ~S~%" (central-x min-bin))
		    (let ((left (* (+ (loop for bin below min-bin sum (aref values (1- t-bins) bin))
				      (/ (aref values (1- t-bins) min-bin) 2))
				   x-bin-size))
			  (right (* (+ (loop for bin from (1+ min-bin) below x-bins sum (aref values (1- t-bins) bin))
				       (/ (aref values (1- t-bins) min-bin) 2))
				    x-bin-size)))
		      (format t "Left: ~F, right: ~F, total: ~F, fraction to left: ~F~%" left right (+ left right) (/ left (+ left right))))))
		(if 2d-p-bins		;p f(p) 2d plot
		    (apply
		     #'gnuplot
		     (if (eq t-measure :dirac) (1+ t-bins) t-bins)
		     2d-p-bins
		     #'(lambda (plot point)
			 (if (eq point :title)
			     (if (eq t-measure :dirac)
				 (format nil "~5F" (* t-min (exp (* plot t-bin-size))))
			       (format nil "~5F to ~5F" 
				       (* t-min (exp (* plot t-bin-size)))
				       (* t-min (exp (* (1+ plot) t-bin-size)))))
			   (let* ((p (central-p point plot))
				  (p2f (- (aref values plot point) (subtract-x2f subtract-coef p)))
				  (error (and sigma (aref sigma plot point))))
			     (and (plusp p2f)	;no point, rather than 0 if no data
				  (< p-min p)
				  (or (eq p-max :infinity) (< p p-max))
				  (if error (values p p2f error)
				    (values p p2f error))))))
		     :styles (or styles (if (> splits 1) :errorlines :linespoints))
		     :title (cond (title title)
				  ((eq t-measure :dirac) (format nil "p n(p)"))
				  (t (format nil " p int x^~3F f(x,p) dlogx for ~5F < x < ~5F" 
					     x-power
					     (if (= x-min-bin 0.0) 0.0 
					       (* pre-x-min (expt (/ pre-x-max pre-x-min)
								  (/ x-min-bin x-prebins))))
					     (if (= x-max-bin (1- x-prebins)) 1
					       (* pre-x-min (expt (/ pre-x-max pre-x-min)
								  (/ x-max-bin x-prebins))))
					     )))
		     :logscale (if loglog (list :x :y) :x)
					;:xrange (cons x-min x-max)
		     :xlabel (cond (xlabel xlabel)
				   (t "p = v/sqrt(1-v^2)"))
		     gnuplot-keys)
		  (apply			; x f(x) 2d plot
		   #'gnuplot
		   (if (eq t-measure :dirac) (1+ t-bins) t-bins)
		   x-bins
		   #'(lambda (plot point)
		       (if (eq point :title)
			   (if (eq t-measure :dirac)
			       (format nil "~5F" (* t-min (exp (* plot t-bin-size))))
			     (format nil "~5F to ~5F" 
				     (* t-min (exp (* plot t-bin-size)))
				     (* t-min (exp (* (1+ plot) t-bin-size)))))
			 (let* ((x (central-x point plot))
				(x2f (- (aref values plot point) (subtract-x2f subtract-coef x)))
				(error (and sigma (aref sigma plot point))))
			   (and (plusp x2f)	;no point, rather than 0 if no data
				(< x-min x x-max)
				(let ((xval (if (prebin-info-scaling info) ;Scaling in file
						(if scaling x		   ;Still want that?
						  ;;midpoint of time bin.  Should be d_h instead.
						  (* x t-min (exp (* (+ plot 0.5) t-bin-size))))
					      (if scaling ;Do scaling now?
						  (/ x  t-min (exp (* t-min (+ plot 0.5) t-bin-size)))
						x))))
				  (if error (values xval x2f error)
				    (values xval x2f)))))))
		   :styles (or styles (if (> splits 1) :errorlines :linespoints))
		   :title (cond (title title)
				((eq t-measure :dirac) (format nil "x^{~A} n(x)" x-power))
				(t (format nil "x^{~A} f(x) for ~5F < p/m < ~5F" 
					   (1+ x-power)
					   (if (= p-min-bin 0.0) 0.0 
					     (* pre-p-min (expt (/ pre-p-max pre-p-min)
								(/ p-min-bin p-prebins))))
					   (if (= p-max-bin (1- p-prebins)) :infinity
					     (* pre-p-min (expt (/ pre-p-max pre-p-min)
								(/ p-max-bin p-prebins)))))))
		   :logscale (if loglog (list :x :y) :x)
					;:xrange (cons x-min x-max)
		   :xlabel (cond (xlabel xlabel)
				 ((eq scaling :mass) "x = m/d_h")
				 (scaling "x = l/d_h")
				 (t "l"))
		   gnuplot-keys))
		))))))


;;Include n(x) from a separate run that kept early loops with this run that excluded early loops.
;;We only work in a single case.  DATA is a single data set indexed by t-bin, x-bin giving f(x)
(defun include-early-loops (directory data main-info t-prebins t-merge
				      x-prebins x-merge pre-x-min x-prebin-size x-power p-merge p-prebins p-bin-size)
  (format t "Including early loops from ~S" directory)
  (let ((info (with-open-file (stream (format nil "~A/sum-early-prebin-info.lisp" directory) :direction :input)
		(read stream))))
    (unless (equalp info main-info)
      (format t "~% Main: ~S" main-info)
      (format t "~%Early: ~S" info)
      (error "Early loops directory ~A must be prebinned the same way as main directories" directory))
    (with-open-file (stream (sum-early-loop-prebin-file directory) :element-type '(unsigned-byte 32))
      (dotimes (t-bin (1+ t-prebins))
	(dotimes (x-bin x-prebins)
	  (dotimes (p-bin p-prebins)
	    (let* ((new-t-bin (floor t-bin t-merge))
		   (new-x-bin (floor x-bin x-merge))
		   (integrand (read-single-double stream))
		   (x (* pre-x-min (exp (* x-bin x-prebin-size)))))
	      (when (= t-bin (* new-t-bin t-merge)) ;Ignore data that we're not using
		(incf (aref data 0 new-t-bin new-x-bin)
		      (* integrand	;This is f(x, p)
			 (/ (expt x x-power)
			    x		   ;Why?
			    p-merge x-merge) ;We combine several samples to get a single density f
			 p-bin-size	     ;f(x) = \int f(x,p) dp, so multiply our averaged f(x,p) by p range
			 ))))))))))


;;This version has early loops.

;;Read one loops.dat file, return array DATA indexed by split, t-bins, x-bins, p-bins
;;Times are conformal.
;;X is l/t or m/t if SCALING set or :mass in PREBIN-INFO, physical length if PHYSICAL is set, or comoving length.
;;Quantity added to bin is x t^3/(Vc x-bin-size p-bin-size t-bin-size), 
;; i.e. we estimate t^3 x f dt dx dp where f is comoving loop production function;
;;If early-loops-only is set, consider only loops created before t-min.  This facilitates merging this run
;; with other runs in which only later loops kept.  It makes sense only when integrating.
;;When using this feature, rename file to sum-early-loops.prebin
(defun bin-loops-file (file prebin-info t-measure early-loops-only)
  (let* ((*era* (prebin-info-era prebin-info))
	 (p-bins (prebin-info-p-bins prebin-info))
	 (p-min (prebin-info-p-min prebin-info))
	 (p-max (prebin-info-p-max prebin-info))
	 (p-bin-size (/ (real-log (/ p-max p-min)) p-bins))
	 (x-bins (prebin-info-x-bins prebin-info))
	 (t-bins (prebin-info-t-bins prebin-info))
	 (errorbar-split (prebin-info-errorbar-split prebin-info))
	 (x-min (prebin-info-x-min prebin-info))
	 (x-bin-size (prebin-info-x-bin-size prebin-info))
	 (t-min (prebin-info-t-min prebin-info))
	 (t-bin-size (prebin-info-t-bin-size prebin-info))
	 (total-size (prebin-info-total-size prebin-info))
	 (comoving-volume (/ (expt total-size 3) (sqrt 2.0)))
	 (scaling (prebin-info-scaling prebin-info))
	 (physical (prebin-info-physical prebin-info))
	 (data (make-array (list (expt errorbar-split 3) 
				 (if (eq t-measure :dirac) (1+ t-bins) t-bins) 
				 x-bins p-bins) :element-type 'double-float :initial-element 0.0)))
    (declare (type (simple-array double-float 4) data))
    (when (> errorbar-split 1)		;Splitting?
      (unless *log-loop-positions*
	(error "Can't compute splits unless ~S is set" '*log-loop-positions*))
      (setup-geometry :total-size total-size :split-factor errorbar-split)) ;Use geometry system to split positions
    (with-open-file (stream file :element-type (loops-file-element-type) :if-does-not-exist nil) ;ignore those never created
      (unless stream (return-from bin-loops-file data)) ;and just return nothing
;;      (declare (optimize speed))		;Declaration here so that type verification on entry does not cause notes
      (handler-case			;Exit on EOF.  Using NIL return spoils type optimizations.
          (loop for x-energy double-float = (read-loop-datum stream) ;scaling length (energy) in units of horizon distance
		for p-momentum double-float = (read-loop-datum stream) ;dimensionless momentum p = v gamma
		for time double-float = (+ (read-loop-datum stream) *offset-loop-times*)
		for l-energy = (* x-energy time)
		for physical-l = (* l-energy (relative-scale-factor time))
		for x-mass = (/ x-energy (sqrt (1+ (expt p-momentum 2.0))))
		for this double-float = (cond ((eq scaling :mass) x-mass)
					      (scaling x-energy)
					      (physical physical-l)
					      (t l-energy)) ;not scaling and not physical means plot vs. comoving l
		with split = 0		;Default split if not splitting
		when *log-loop-positions*
		do (let ((x (read-loop-datum stream)) ;Read position
			 (y (read-loop-datum stream))
			 (z (read-loop-datum stream)))
		     (when (> errorbar-split 1) ;Splitting?
		       (setq split (split-by-position x y z))))
		when *log-loop-velocities*
		do (read-loop-datum stream) (read-loop-datum stream) (read-loop-datum stream) ;Skip velocity
;		if (> x-energy largest-x) do (setf largest-x x-energy) and do (setf largest-x-t time)
;		if (< p-momentum smallest-p) do (setf smallest-p p-momentum) and do (setf smallest-p-t time)
 		if (minusp x-energy) do (warn "ignoring negative energy ~F" x-energy)
		else
		when (if (eq t-measure :dirac) ;Decide whether to keep loop.  If integrating,
			 (or (not early-loops-only) ;always keep except if we're dealing only with early loops
			     (< time t-min))	   ;only keep early
		       (<= t-min time))		   ;Not integrating: keep if after t-min
		do (let ((t-bin (fixnum-floor (/ (real-log (/ time t-min)) t-bin-size)))
			 (x-bin (max 0
				     (min (1- x-bins)
					  (fixnum-floor (/ (real-log (/ this x-min)) x-bin-size))))) 
			 (p-bin (max 0                ;don't ignore any loops, overfill first bin instead
				     (min (1- p-bins) ;don't ignore any loops, overfill last bin instead
					  (fixnum-floor (/ (real-log (/ p-momentum
									p-min)) 
							   p-bin-size)))))) ;bin log p
		     (when (< t-bin t-bins) ;Below maximum time
		       (cond ((eq t-measure :dirac) ;here, t-bin could be negative
			      (loop for t-slice from (max 0 (1+ t-bin)) to t-bins ;scan over all later time slices (up to t-bins + 1 of them)
				    for t-prime = (* t-min (exp (* t-slice t-bin-size))) ;time of slice = future edge of t-bin
				    for x-prime = (if (eq scaling :mass) (dynamic-loop-x-mass x-mass time t-prime)  
						    (dynamic-loop-x x-mass p-momentum time t-prime)) ;value of x at time of slice
				    while (<= x-min x-prime) ;give up if loop shrinks out of range
				    for x-bin-prime = (fixnum-floor (/ (real-log (/ x-prime x-min)) x-bin-size))
				    when (< x-bin-prime x-bins)
				    ;; number of loops divided by log interval in x gives x p n(x,p,t) a^3 V_c
				    ;; we want d_h^3 x p n(x,p,t) so extra factor of t^3 / V_c
				    do (incf (aref data split t-slice x-bin-prime p-bin)
					     (/ (expt t-prime 3.0)
						comoving-volume x-bin-size p-bin-size))))	;t^3 x p n(x,p,t) dlogx dlogp
			     (t
			      (when (< x-bin x-bins)
				(incf (aref data split t-bin x-bin p-bin)
				      ;;If we just take the number of loops and divide by the
				      ;;logarithmic intervals in t, p, and l, we get t l p g(l,p,t) a^3 V_c
				      ;;We want x^2 p f(x,p) = d_h^3 l^2 p g(l,p,t) so we need an extra
				      ;;factor of t^3 x / V_c.  We work in conformal time, so d_h = a t with no 2 or 3.
				      (/ (* this (expt time 3.0))
					 comoving-volume t-bin-size x-bin-size p-bin-size)
				      )))))))
	  (end-of-file () nil)))
;    (format t "    largest x is ~D at time ~D    smallest p is ~D at time ~D~%" largest-x largest-x-t smallest-p smallest-p-t)
    data))

(defun subtract-x2f (coef-list x)
  (unless coef-list (return-from subtract-x2f 0.0))
  (* (nth 0 coef-list) (log (/ x (nth 1 coef-list)))))

;;With early loops features
(defun bin-loops-files (directory
			&key (t-bins 24) (x-bins 120) (p-bins 1) 
			(t-min 50.0) t-max
			(x-min 1d-8) x-max (p-min 1d-2) (p-max 1d3)
			(scaling t)	;If NIL, use l instead of x, if :mass use x = m/t instead of E/t
			(physical t)	;If NIL, use conformal length
			(errorbar-split 1) ;Compute error bars by splitting
			(integrated nil) ;if NIL compute just f(x)dxdt binning, if T compute n(x,t)dx
			only-early-loops ;If set, integrate only loops formed before t-min
			submit)		;Submit batch jobs to do work.  # to submit or T
  (unless scaling (error "Only scaling prebinning is currently implemented"))
  (setq directory (merge-pathnames directory batch-root-directory))
  (unless (probe-file directory)
    (error "No such directory ~A" directory))
  (format t "~&Binning loops...") (force-output)
  (let* ((run-info (read-run-info-file directory))
	 (*era* (run-info-era run-info)) ;Used for cosmological data
	 (total-size (double-float (run-info-total-size run-info)))
	 (start (run-info-start-time run-info))
	 (initial-time (run-info-start-time run-info))
	 ;;The following may be wrong if you didn't actually run until the default ending time
	 (t-end (default-simulation-end total-size initial-time nil)) ;FIX 
	 (t-min (or t-min start))	
	 (t-max (cond (t-max t-max)	;last time when a loop can be produced which is relevant
		      (t (+ start (light-crossing-time total-size)))))
	 (x-max (or x-max (/ (loop-length-i t-max t-max t-end) t-max 3))) ;FIX
	 (prebin-info (make-prebin-info :era *era* :physical physical :scaling scaling
					:p-bins p-bins
					:p-min p-min
					:p-max p-max
					:x-bins x-bins :t-bins t-bins :errorbar-split errorbar-split
					:x-min x-min :x-bin-size (/ (log (/ x-max x-min)) x-bins)
					:t-min t-min 
					:t-bin-size (/ (log (/ t-max t-min)) t-bins)
					:total-size total-size))
	 (t-measure (if integrated :dirac :riemann)))
    (write-prebin-info prebin-info directory)
    (let ((end (loop for worker from 0						;Find how many files there are
		     unless (probe-file (worker-subdirectory directory worker))	;don't care if worker has a file or not
		     return worker)))
      (cond (submit			;Do with batch job
	     (when (eq submit t)
	       (setq submit (if integrated 100 10))) ;default job number
	     (load "load")			    ;Must recompile or we get races
	     (let ((old-files (directory (prebin-success-files directory))))
	       (when old-files
		 (format t "Deleting old success files...") (force-output)
		 (dolist (file old-files) (delete-file file))
		 (format t "done.~%")))
	     (loop for job below submit
		   do (do-submit directory
				 (format nil "prebin-~D" job) (format nil "prebin-~D-" job) batch-flags
				 `(prebin-file-job
				   ,job
				   ,t-measure
				   ,only-early-loops
				   ,@(loop for worker from job by submit below end ;0, 10, 20 ...
					   collect worker))
				 :load-file (format nil "~A/load" (sb-unix:posix-getcwd))))
	     (format t "Waiting for jobs...") (force-output)
	     (loop for job below submit
		   do (loop until (probe-file (prebin-success-file directory job)) do (sleep 1))
		   do (format t "~D " job) (force-output)))
	    (t				;Do right now
	     (dotimes (worker end)
	       (format t "~D " worker) (force-output)
	       (prebin-file (loop-spectrum-file directory worker) prebin-info t-measure only-early-loops))))
      (combine-prebin-files directory :integrated integrated))))

(defun prebin-file-job (job t-measure &rest workers)
  (let ((info (read-prebin-info)))
    (format t "Prebin job ~D~%" job)
    (dolist (worker workers)
      (let ((file (format nil "worker-~D/loops.dat" worker)))
	(format t "Processing file ~A~%" file)
	(prebin-file file info t-measure only-early-loops)
	)))
  (with-open-file (stream (prebin-success-file nil job) :direction :output))) ;Create empty file to say success

(defun prebin-file (file prebin-info t-measure only-early-loops)
  (if (eq t-measure :dirac)
      (write-prebin-data (merge-pathnames "sum-loops.prebin" file) (bin-loops-file file prebin-info t-measure only-early-loops) prebin-info t-measure)
    (write-prebin-data (merge-pathnames "loops.prebin" file) (bin-loops-file file prebin-info t-measure only-early-loops) prebin-info t-measure)))

(defun sum-early-loop-prebin-file (directory &optional worker-number)
  (format nil "~A/sum-early-loops.prebin" (if worker-number (worker-subdirectory directory worker-number)
				      directory)))

;;Version with normalization
(defun compute-loops-sigma (data normalize-data)
  (destructuring-bind (splits t-bins x-bins) (array-dimensions data)
    (let ((values (make-array (list t-bins x-bins)))
	  (sigma (and (> splits 1) (make-array (list t-bins x-bins)))))
      (dotimes (t-bin t-bins)
	(dotimes (x-bin x-bins)
	  (loop for split below splits
		for normalize = (if normalize-data (aref normalize-data split t-bin) 1.0)
		for this = (/ (aref data split t-bin x-bin) normalize)
		sum this into total
		sum (expt this 2) into total-square
		finally
		(setf (aref values t-bin x-bin) total)
		(when (> splits 1)
		  ;;Let Xi = value in this bin in ith split, X = Sum Xi.
		  ;;The mean of the Xi is Xm = X/N.
		  ;;The variance of the Xi can be estimated by Sum(Xi - Xm)^2/(N-1)
		  ;; = (Sum(Xi^2) - N Xm^2)/(N-1) = (Sum(Xi^2) - X^2/N)/(N-1).
		  ;;The expected variance of X is then N times larger, so it is
		  ;;(N Sum(Xi^2) - X^2)/(N-1).  The -1 is Bessel's correction.
		  (setf (aref sigma t-bin x-bin) (sqrt (/ (- (* total-square splits) 
							     (expt total 2)) 
							  (1- splits)  ;Bessel's correction
							  )))))))
      (values values sigma))))

;;Print data for a single bin in loops-graph
      (when print-bin-data
	(let ((multiplier (ecase scaling
			    (t 1)
			    ;;x=l/t instead of x=l/d_h.
			    (:physical (horizon-size-factor)))))
	  (format t "Data for bin ~D, x = ~S...~S~%" 
		  print-bin-data
		  (* pre-x-min multiplier (exp (* print-bin-data x-bin-size)))
		  (* pre-x-min multiplier (exp (* (1+ print-bin-data) x-bin-size)))))
	(loop for t-bin below (if integrated (1+ t-bins) t-bins)
	      do
	      (if integrated
		     (format t "~5F" (* t-min (exp (* t-bin t-bin-size))))
			   (format t "~5F to ~5F" 
				   (* t-min (exp (* t-bin t-bin-size)))
				   (* t-min (exp (* (1+ t-bin) t-bin-size)))))
	      (format t " ~S~%" (aref values t-bin print-bin-data))))

;;Repeatedly increase N until the second half of the harmonics have less than TOLERANCE of the total
(defun gravitational-power-1-guess (a-hats a-sigmas b-hats b-sigmas omega
					   start-n &key (max-n (expt 2 23)) (tolerance 0.005) (verbose t))
  (when verbose (format t ".") (force-output))
  (loop with n = start-n
	for spectrum = (gravitational-spectrum-1 a-hats a-sigmas b-hats b-sigmas omega n)
	for harmonics = (length spectrum) ;Actual number returned
	for first-half = (loop for k from 1 below (floor harmonics 2)
			       sum (aref spectrum k))
	for second-half = (loop for k from (floor harmonics 2) below harmonics
				sum (aref spectrum k))
	for total = (+ first-half second-half)
	for fraction = (/ second-half total)
;;	do (format t "~D harmonics: ~S total, ~S fraction in second half~%" harmonics total fraction)
	when (< fraction tolerance) do (return (values total harmonics)) ;Time cost is about 5us/harmonic
	;;Assuming inverse-linear fall off, guess out how many to use.
	do (setq n (ceiling (* harmonics (/ fraction tolerance))))
;;	do (format t "Requesting ~D harmonics~%" n)
	when (> n max-n)
	do (cond ((>= harmonics max-n)	;Already tried maximum
		  (warn "Not trying to compute ~D harmonics, even though last second-half fraction was ~S"
			n fraction)
		  (return (values total max-n)))
		 (t (setq n max-n)))	;Try one last time with maximum
        do (when verbose (format t "~36R" (- (round (log n 2)) 10)) (force-output))
	))

;;I_n projected in some direction
(defun slow-gravity-wave-project (a-hats sigmas omega k project)
  (check-sigmas sigmas)
  (let ((result 0.0))
    (loop with count = (length sigmas)
	  with l = (aref sigmas (1- count)) ;Length of loop
	  with expt = (* (complex 0 -1) (/ (* 2 pi k) l))
	  for index below count
	  for sigma = 0.0 then next-sigma    ;Start of segment
	  for a = zero-3vector then next-a   ;Start of segment
	  for next-sigma = (aref sigmas index) ;end of segment
	  for a-hat = (aref a-hats index)      ;direction of segment
	  for next-a = (3vector+ a (3vector-scale a-hat (- next-sigma sigma))) ;end of segment
	  for scale = (/ (- (exp (* expt (- next-sigma (3vector-dot omega next-a))))
			    (exp (* expt (- sigma (3vector-dot omega a)))))
			 (- 1 (3vector-dot omega a-hat)))
	  do (format t "f = ~S, denom ~S norm ~S~%" (/ (loop for coordinate below 3 sum (* (aref a-hat coordinate) (aref project coordinate)))
				      (- 1 (3vector-dot omega a-hat))) (- 1 (3vector-dot omega a-hat)) (3vector-length a-hat))
	  (incf result (loop for coordinate below 3 sum (* (aref a-hat coordinate) (aref project coordinate) scale)))
	  finally
	  (return result))))

;;This version returns old and new spectra.
(defun gravity-wave-with-exceptions (hats sigmas omega n threshold)
  (check-sigmas sigmas)
  (multiple-value-bind (spectrumx spectrumy n exceptions) (gravity-wave-1 hats sigmas omega n threshold)
    (let ((original-spectrumx (copy-seq spectrumx))
	  (original-spectrumy (copy-seq spectrumy)))
      (multiple-value-bind (iperp ixy) (process-gravity-wave spectrumx spectrumy n)
	(loop for (start-loc end-loc coefficientx coefficienty) in exceptions ;Now modify spectra
	      do (loop for j from 1 below n
		       for jj = (* 2 j)
		       for start-phase = (* -2 pi j start-loc)
		       for end-phase = (* -2 pi j end-loc)
		       for re = (- (cos end-phase) (cos start-phase)) ;real part of the difference of exponentials
		       for im = (- (sin end-phase) (sin start-phase)) ;imaginary part of e^-()end - e^-()start
		       do
		       (incf (aref spectrumx jj) (* coefficientx re))
		       (incf (aref spectrumx (1+ jj)) (* coefficientx im))
		       (incf (aref spectrumy jj) (* coefficienty re))
		       (incf (aref spectrumy (1+ jj)) (* coefficienty im))))
	(multiple-value-bind (extended-iperp extended-ixy) (process-gravity-wave spectrumx spectrumy n)
	  (values iperp ixy exceptions extended-iperp extended-ixy original-spectrumx original-spectrumy spectrumx spectrumy))))))

;;Quartic correction of gravitational wave spectra

;;This is the old version where we extend by the quartic calculation with nearby directions
(defun binned-gravitational-spectrum-hats (a-hats a-sigmas b-hats b-sigmas omega direct-n
						  &key  (total-n direct-n) (bin-size 2.0) (threshold 0.0))
  (mirror-images (check-sigmas a-sigmas))
  (multiple-value-bind (bins error) (round (log total-n 2.0) (log bin-size 2.0)) ;Total number of bins
    (unless (< (abs error) 1e-14) (error "Bin size ~S did not go evenly into total frequencies ~D" bin-size total-n))
    (multiple-value-bind (iperp ixy iexceptions extended-iperp extended-ixy)
	(gravity-wave-with-exceptions a-hats a-sigmas omega direct-n threshold)
      (setq direct-n (length iperp))	;Actual number directly computed
      (multiple-value-bind (direct-bins error) (round (log direct-n 2.0) (log bin-size 2.0)) ;Number of bins directly computed
	(unless (< (abs error) 1e-14) (error "Bin size ~S did not go evenly into directly computed frequencies ~D" bin-size direct-n))
	(multiple-value-bind (jperp jxy jexceptions extended-jperp extended-jxy)
	    (gravity-wave-with-exceptions b-hats b-sigmas omega direct-n threshold)
	  (let* ((spectrum (spectrum-from-ij iperp ixy jperp jxy))			 ;spectrum without nearby points
		 (extended-spectrum (if (or iexceptions jexceptions) 
					(spectrum-from-ij extended-iperp extended-ixy extended-jperp extended-jxy)
				      spectrum))) ;Nothing to do
	    (format t "~D freqs:" direct-n) (force-output)
	    (format t "Low-f power restricted ~S unrestricted ~S, exceptions: I: ~S J: ~S~%"
		    (reduce #'+ spectrum) (reduce #'+ extended-spectrum)
		    (length iexceptions) (length jexceptions))
	    (let ((uncorrected (bin-gravitational-spectrum extended-spectrum total-n bin-size)) ;Bin low-f data
		  (ifit (fit-gravitational-spectrum iperp)) ;approximate spectrum from faraway points as |I_perp|^2 = ifit/n^2
		  (jfit (fit-gravitational-spectrum jperp))
		  ;;Put corrections in separate arrays to facilitate debugging
		  (correction-0 (make-array bins :element-type 'double-float)) ;extrapolated I and J
		  (correction-2 (make-array bins :element-type 'double-float)) ;one extrapolation * exceptions
		  (correction-4 (make-array bins :element-type 'double-float)) ;exceptions * exceptions
		  (power (make-array bins :element-type 'double-float))       ;total corrected power
		  (no-exceptions (bin-gravitational-spectrum spectrum total-n bin-size))) ;Power from distant directions only
	      ;;Add contributions from exceptions in I and J
	      (loop with idata = (exceptions-data iexceptions)
		    with jdata = (exceptions-data jexceptions)
		    for bin below bins
		    for start-n = (ceiling (* (expt bin-size bin) (- 1 1e-14)))
		    for end-n = (ceiling (* (expt bin-size (1+ bin)) (- 1 1e-14))) ;exclusive end
		    do (setf (aref power bin)
			     (+ (aref uncorrected bin)
				(if (< bin direct-bins) 0.0
				  (+ (setf (aref correction-0 bin) (correct-gravitational-power-0 ifit jfit start-n end-n))
				     (setf (aref correction-2 bin) (+ (correct-gravitational-power-2 idata jfit start-n end-n)
								      (correct-gravitational-power-2 jdata ifit start-n end-n)))
				     (setf (aref correction-4 bin) (correct-gravitational-power-4 idata jdata start-n end-n))
				     )))))
	      (values power uncorrected correction-0 correction-2 correction-4 no-exceptions))))))))

;;Return the Lerch zeta function zeta(x,a,2), where
;;zeta(x,a,s) = sum_{n=0}^infty e^{2 pi i n x}/(a+n)^2
(defun lerch-zeta (x a)
  (setq x (mod x 1))			;Mod out 2pi in phase
  (let ((conjugate 1))
    (when (> x 0.5)			;e^{2 pi i n (1 - x)} = e^{-2 pi i n x} = e^{2 pi i n x}*^
      (setq x (- 1.0 x)
	    conjugate -1))
    (let* ((index (floor (* (- (log a 2.0) (lerch-data-first-power *lerch-data*))
			    (lerch-data-power-step-denominator *lerch-data*))))) ;a = ceiling(2^(first+index/denom))
      (unless (= (ceiling (expt 2.0 (+ (lerch-data-first-power *lerch-data*)
				       (/ (double-float index) (lerch-data-power-step-denominator *lerch-data*)))))
		 a)
	(error "A = ~S did not map properly to slot in Lerch data" a))
      (let* ((real (aref (lerch-data-real *lerch-data*) index))
	     (imaginary (aref (lerch-data-imaginary *lerch-data*) index))
	     (d (/ 200.0 a a)))		;Offset for logarithm
	(complex
	 (exp (interpolate real (log (+ d x)))) ;real part stored as log
	 (* (interpolate imaginary (log (+ d x)))
	    conjugate))))))		;Conjugate if we used 1-x above


;;Return s(x,n) = sum_{k=n}^infty cos(2 pi n x)/n^2 = Re[exp(2 pi i n x) sum_{k=0}^infty exp(2 pi i k x)/(n+k)^2]
(defun sum-cos-n2 (x n)
  (realpart (* (exp (complex 0 (* 2 pi n x))) (lerch-zeta x n))))

(defun test-sum-cos-n2 (x n1 n2)
  (values (- (sum-cos-n2 x n1) (sum-cos-n2 x n2))
	  (loop for n from n1 below n2
		sum (/ (cos (* 2 pi n x)) n n))))
		 
(defun plot-ij-binned-gravitational-spectrum-hats (a-hats a-sigmas b-hats b-sigmas omega n bin-size)
  (mirror-images (check-sigmas a-sigmas))
  (multiple-value-bind (iperp ixy)
      (gravity-wave a-hats a-sigmas omega n)
    (multiple-value-bind (jperp jxy)
	(gravity-wave b-hats b-sigmas omega n)
      (let* ((spectrum (spectrum-from-ij iperp ixy jperp jxy)) ;Conventional calculation
	     (power (bin-gravitational-spectrum spectrum (length spectrum) bin-size))
	     (scaled-i (make-array (length iperp)))
	     (scaled-j (make-array (length jperp))))
	(dotimes (index (length iperp))	;Multiply by harmonic first so it can be done individually
	  (setf (aref scaled-i index) (* index (aref iperp index)))
	  (setf (aref scaled-j index) (* index (aref jperp index))))
	(let* ((binned-i (bin-gravitational-spectrum scaled-i (length iperp) bin-size))
	       (binned-j (bin-gravitational-spectrum scaled-j (length jperp) bin-size))
	       (bins (length binned-j))
	       (ij-spectrum (make-array bins)))
	  ;;bin average of I^2J^2 may be approximated by averaging first and then squaring
	  ;;but since w euse sums, we must divide by number of items
	  (loop for bin below bins
		for count = (bin-harmonic-count bin-size bin)
		do (setf (aref ij-spectrum bin)
			 (if (plusp count)
			     (/ (* 8 pi (aref binned-i bin) (aref binned-j bin)) count)
			   0.0)))	;bin with no harmonics
	  (gnuplot 2 bins #'(lambda (plot bin)
			      (if (eq bin :title) (nth plot '("conventional" "i, j binned separately"))
				(values (expt bin-size bin)
					(aref (ecase plot (0 power) (1 ij-spectrum)) bin))))
		   :styles :lines :logscale :y))))))

	    


	    
		      

;;Here when hats and sigmas have already been computed
(defun binned-gravitational-spectrum-hats (a-hats a-sigmas b-hats b-sigmas omega direct-n
						  &key  (total-n direct-n) (bin-size 2.0) (threshold 0.0))
  (mirror-images (check-sigmas a-sigmas))
  (multiple-value-bind (bins error) (round (log total-n 2.0) (log bin-size 2.0)) ;Total number of bins
    (unless (< (abs error) 1e-14) (error "Bin size ~S did not go evenly into total frequencies ~D" bin-size total-n))
    (multiple-value-bind (iperp ixy) (gravity-wave a-hats a-sigmas omega direct-n)
      (setq direct-n (length iperp))	;Actual number directly computed
      (multiple-value-bind (direct-bins error) (round (log direct-n 2.0) (log bin-size 2.0)) ;Number of bins directly computed
	(unless (< (abs error) 1e-14) (error "Bin size ~S did not go evenly into directly computed frequencies ~D"
					     bin-size direct-n))
	(multiple-value-bind (jperp jxy) (gravity-wave b-hats b-sigmas omega direct-n threshold)
	  (let* ((spectrum (spectrum-from-ij iperp ixy jperp jxy)) ;spectrum through direct-n
		 (power (bin-gravitational-spectrum extended-spectrum total-n bin-size)) ;Bin low-f data
		 (iperp-extension (binned-perp-direct a-hats a-sigmas omega direction1 direction2 bin-size direct-bins))
		 (jperp-extension (binned-perp-direct b-hats b-sigmas omega direction1 direction2 bin-size direct-bins)))
		 (extended-spectrum (if (or iexceptions jexceptions) 
					(spectrum-from-ij extended-iperp extended-ixy extended-jperp extended-jxy)
				      spectrum)))

	    (loop bin from direct-bins below bins
		  do (setf (aref power bin)
			   (/ (* 8 pi (* (aref iperp-extension harmonic) (aref jperp-extension harmonic))
				 ))))

	    (format t "~D freqs:" direct-n) (force-output)
	    (format t "Low-f power restricted ~S unrestricted ~S, exceptions: I: ~S J: ~S~%"
		    (reduce #'+ spectrum) (reduce #'+ extended-spectrum)
		    (length iexceptions) (length jexceptions))
	    (let ((ifit (fit-gravitational-spectrum iperp)) ;approximate spectrum from faraway points as |I_perp|^2 = ifit/n^2
		  (jfit (fit-gravitational-spectrum jperp))
		  ;;Put corrections in separate arrays to facilitate debugging
		  (correction-0 (make-array bins :element-type 'double-float)) ;extrapolated I and J
		  (correction-2 (make-array bins :element-type 'double-float)) ;one extrapolation * exceptions
		  (correction-4 (make-array bins :element-type 'double-float)) ;exceptions * exceptions
		  (power (make-array bins :element-type 'double-float))       ;total corrected power
		  (no-exceptions (bin-gravitational-spectrum spectrum total-n bin-size))) ;Power from distant directions only
	      ;;Add contributions from exceptions in I and J
	      (loop with idata = (exceptions-data iexceptions)
		    with jdata = (exceptions-data jexceptions)
		    for bin below bins
		    for start-n = (ceiling (* (expt bin-size bin) (- 1 1e-14)))
		    for end-n = (ceiling (* (expt bin-size (1+ bin)) (- 1 1e-14))) ;exclusive end
		    do (setf (aref power bin)
			     (+ (aref uncorrected bin)
				(if (< bin direct-bins) 0.0
				  (+ (setf (aref correction-0 bin) (correct-gravitational-power-0 ifit jfit start-n end-n))
				     (setf (aref correction-2 bin) (+ (correct-gravitational-power-2 idata jfit start-n end-n)
								      (correct-gravitational-power-2 jdata ifit start-n end-n)))
				     (setf (aref correction-4 bin) (correct-gravitational-power-4 idata jdata start-n end-n))
				     )))))
	      (values power uncorrected correction-0 correction-2 correction-4 no-exceptions)))))))

(defun test-binned-gravitational-spectrum-hats (a-hats a-sigmas b-hats b-sigmas omega direct-n
						       &key  (total-n direct-n) (bin-size 2.0) threshold)
  (multiple-value-bind (power uncorrected correction-0 correction-2 correction-4)
      (binned-gravitational-spectrum-hats a-hats a-sigmas b-hats b-sigmas omega direct-n
					  :total-n total-n :bin-size bin-size :threshold threshold)
    (declare (ignore uncorrected))
    (let ((direct (binned-gravitational-spectrum-hats a-hats a-sigmas b-hats b-sigmas omega total-n :bin-size bin-size)))
      (multiple-value-bind (power1 uncorrected1 correction-01 correction-21 correction-41 without-exceptions)
	  ;;Spectrum up to total-n with exceptions excluded
	  (binned-gravitational-spectrum-hats a-hats a-sigmas b-hats b-sigmas omega total-n
					  :total-n total-n :bin-size bin-size :threshold threshold)
	(declare (ignore power1 uncorrected1 correction-01 correction-21 correction-41))
	(gnuplot 6 (length power)
		 #'(lambda (plot point)
		     (if (eq point :title) (nth plot '("directly computed" "without including exceptions"
						       "correction 0" "correction 2" "correction 4" "corrected"
						       ))
		       (values point (aref (ecase plot
					     (0 direct) (1 without-exceptions) (2 correction-0) (3 correction-2)
					     (4 correction-4) (5 power))
					   point))))
		 :logscale :y
		 :styles (loop for i from 1 to 6
			       collect (format nil "lines lt ~D" (if (>= i 5) (1+ i) i))) ;avoid invisible yellow
		 )))))
  
	       

;;Return a list of complex corrections to I_x and I_y for harmonic j due to exceptions
(defun exceptions-corrections (exceptions j)
  (loop for (start-loc end-loc coefficientx coefficienty) in exceptions
	for start-phase = (* -2 pi j start-loc)
	for end-phase = (* -2 pi j end-loc)
	for ee = (- (exp (complex 0 end-phase)) (exp (complex 0 start-phase)))
	sum (* coefficientx ee) into x
	sum (* coefficienty ee) into y
	finally (return (list x y))))

(defun test-i-correction-phase (a-hats a-sigmas omega start-n end-n threshold1 &optional threshold2)
  (multiple-value-bind (iperp ixy iexceptions extended-iperp extended-ixy original-spectrumx)
      (gravity-wave-with-exceptions a-hats a-sigmas omega end-n threshold1)
    (declare (ignore ixy  extended-ixy iperp extended-iperp))
      (format t "~D exceptions~%" (length iexceptions))
    (multiple-value-bind (iperp ixy iexceptions2 extended-iperp extended-ixy original-spectrumx2)
	(and threshold2 (gravity-wave-with-exceptions a-hats a-sigmas omega end-n threshold2))
      (declare (ignore iperp ixy extended-ixy extended-ixy extended-iperp))
      (format t "~D exceptions~%" (length iexceptions2))
      (let ((histogram (make-array 100 :initial-element 0.0)))
	(loop for j from start-n below end-n
	      for jj = (* j 2)
	      for (x1 y1) = (exceptions-corrections iexceptions j)
	      for (x2 y2) = (exceptions-corrections iexceptions2 j)
	      for old = (complex (aref original-spectrumx jj) (aref original-spectrumx (1+ jj)))
	      for old2 = (complex (aref original-spectrumx jj) (aref original-spectrumx2 (1+ jj)))
	      for phase = (mod (phase (* x1 (conjugate old2))) (* 2 pi))
	      do (incf (aref histogram (floor (* (/ phase 2 pi) 100)))))
	(gnuplot 1 100
		 #'(lambda (plot point)
		     (declare (ignore plot))
		     (unless (eq point :title) 
		       (values (/ (* point 2 pi) 100)
			       (aref histogram point)))))
	))))

(defun test-i-correction (a-hats a-sigmas omega direct-n &key threshold (bin-size 2.0))
  (multiple-value-bind (iperp ixy iexceptions extended-iperp extended-ixy original-spectrumx original-spectrumy)
      (gravity-wave-with-exceptions a-hats a-sigmas omega direct-n threshold)
    (declare (ignore ixy  extended-ixy))
    (format t "~D exceptions~%" (length iexceptions))
    (let* ((binned (bin-gravitational-spectrum iperp direct-n bin-size))
	   (binned-extended (bin-gravitational-spectrum extended-iperp direct-n bin-size))
	   (bins (length binned))
	   (correction (make-array bins :initial-element 0.0))
	   (cross-term (make-array bins :initial-element 0.0)))
      (loop for bin from (floor bins 2) below bins	;Don't do first half
	    for start-n = (ceiling (* (expt bin-size bin) (- 1 1e-14)))
	    for end-n = (ceiling (* (expt bin-size (1+ bin)) (- 1 1e-14))) ;exclusive end
	    do (setf (aref correction bin)	;Correction is |I_perp|^2 considering only exceptions
		     (/ (loop for (loca1 ca1x ca1y) in (exceptions-data iexceptions)
			      sum (loop for (loca2 ca2x ca2y) in (exceptions-data iexceptions)
					for x = (- loca2 loca1)
					sum (* (+ (* ca1x ca2x) (* ca1y ca2y)) 
					       (- (sum-cos-n2 x start-n) (sum-cos-n2 x end-n)))))
			4 pi pi))
	    do (setf (aref cross-term bin) ;Change in |I_perp|^2 due to one exception and one faraway a'
		     (loop for j from start-n below end-n
			   for jj = (* j 2)
			   sum (loop for (start-loc end-loc coefficientx coefficienty) in iexceptions
				     for start-phase = (* -2 pi j start-loc)
				     for end-phase = (* -2 pi j end-loc)
				     for re = (- (cos end-phase) (cos start-phase))
				     for im = (- (sin end-phase) (sin start-phase))
				     sum (* coefficientx re) into rx
				     sum (* coefficientx im) into ix
				     sum (* coefficienty re) into ry
				     sum (* coefficienty im) into iy
				     finally (return
					      (/ (+ (* (aref original-spectrumx jj) rx)
						    (* (aref original-spectrumx (1+ jj)) ix)
						    (* (aref original-spectrumy jj) ry)
						    (* (aref original-spectrumy (1+ jj)) iy))
						 2 pi pi j j))))))
      (gnuplot 6 (length binned)
	       #'(lambda (plot point)
		   (if (eq point :title)
		       (nth plot '("extended by gw-with-e" "far away only" "our correction" "faraway + our correction"
				   "neg cross term" "faraway + corr + cross"))
		     (values point
			     (ecase plot
			       (0 (aref binned-extended point))
			       (1 (aref binned point))
			       (2 (aref correction point))
			       (3 (+ (aref binned point) (aref correction point)))
			       (4 (- (aref cross-term point)))
			       (5 (+ (aref binned point) (aref correction point) (aref cross-term point)))))))
	       :styles :lines :logscale :y))))

;;Accepts lists of (loc coefficientx coefficienty), where loc is the thing that multiplies 2 pi i n in the exponent and coefficient
;;is the prefactor, so thus I_x^n = sum_j icoef_j exp(-2 pi i n iloc_j)/(2 pi n) and similarly J_x^n.
;;Return the exceptional contribution to 8 pi sum_{k=startn}^{endn-1} |I_perp|^2 |J_perp|^2
(defun correct-gravitational-power-4 (idata jdata start-n end-n)
  (/ (loop for consa1 on idata
	   for (loca1 ca1x ca1y) = (car consa1)
	   sum (loop for consa2 on consa1 ;Sum only over j<j'
		     for (loca2 ca2x ca2y) = (car consa2)
		     sum (* (if (eq consa1 consa2) 1.0 2.0) ;2 for j<->j' except when they are equal
			    (+ (* ca1x ca2x) (* ca1y ca2y))
			    ;;The same trick doesn't work again because we need both
			    ;;cos(p_j - p_j' + q_k - q_k') and cos(p_j - p_j' - q_k + q_k')
			    (loop for (locb1 cb1x cb1y) in jdata	
				  sum (loop for (locb2 cb2x cb2y) in jdata
					    for x = (+ (- loca2 loca1) (- locb2 locb1))
					    ;;Get sum_start^{end-1} by subtraction
					    sum (* (- (sum-cos-n2 x start-n) (sum-cos-n2 x end-n)) ;Sum from start-n to end-n - 1.
						   (+ (* cb1x cb2x) (* cb1y cb2y))))))))
     2 (expt pi 3)))

;;idata is a list of (loc coefficientx coefficienty) and jbeta is the factor in |J_perp|^2 = jbeta/n^2
;;Return the exceptional-I contribution to 8 pi sum_{k=startn}^{endn-1} |I_perp|^2 |J_perp|^2
;;This can also be called with I and J switched.
(defun correct-gravitational-power-2 (idata jbeta start-n end-n)
  (* (/ 2 pi)				;8 pi / (2 pi)^2
     (loop for consa1 on idata
	   for (loca1 ca1x ca1y) = (car consa1)
	   sum (loop for consa2 on consa1 ;Sum only over j<j'
		     for (loca2 ca2x ca2y) = (car consa2)
		     for x = (- loca2 loca1)
		     sum (* (if (eq consa1 consa2) 1.0 2.0) ;2 for j<->j' except when they are equal
			    (+ (* ca1x ca2x) (* ca1y ca2y))
			    jbeta
			    (- (sum-cos-n2 x start-n) (sum-cos-n2 x end-n))))))) ;Sum from start-n to end-n - 1.

(defun correct-gravitational-power-0 (ifit jfit start-n end-n)
  ;;Extrapolate fits from faraway points.  sum_{n=m}^infty 1/n^2 = psi'(m)
  ;;where psi' is the trigamma function (almost 1/m).
  (* 8 pi ifit jfit
     (- (gsl:psi-n 1 (double-float start-n)) (gsl:psi-n 1 (double-float end-n)))))

;;Fill in the sum of |I_perp|^2 (or |J_perp|^2) in each bin
;; I_perp =  1/(2 pi n i) a'_x/y / (1-Omega.a')
;;            [exp{-2 pi j (sigma_{i+1} - Omega.a_{i+1}) - exp{-2 pi j (sigma_i - Omega.a_i)}]
(defun binned-perp-direct (perp hats sigmas omega direction1 direction2 bin-size first-bin)
  (loop with elements = (gravity-wave-elements hats sigmas omega direction1 direction2)
	with count = (length elements)
	for bin from first-bin below (length perp)
	do (setf (aref perp bin)
		 (/ (loop for index1 below count
			  for (loc1 c1x c1y) = (aref elements index1)
			  sum (loop for index2 from index1 below count ;Sum only over j<j'
				    for (loc2 c2x c2y) = (aref elements index2)
				    for x = (- loc2 loc1)
				    sum (* (if (eq index1 index2) 1.0 2.0) ;2 for j<->j' except when they are equal
					   (+ (* c1x c2x) (* c1y c2y))
					   (- (sum-cos-n2 x (bin-start-harmonic bin-size bin))
					      (sum-cos-n2 x (bin-end-harmonic bin-size bin))))))
		    4 pi pi))))

;;Return an array of (phase coefficient1 coefficient2)
;;I^k = sum (coefficient1 direction1 + coefficient2 direction2) / (2 pi i k) exp(-2 pi i k phase)
(defun gravity-wave-elements (hats sigmas omega direction1 direction2)
  (loop with n = (length sigmas)
	with result = (make-array (* n 2))
	with locations = (gravity-wave-locations hats sigmas omega)
	for index below n
	for next-index = (mod (1+ index) n)
	for hat = (aref hats index)
	for denominator double-float = (/ (3vector-squared-length (3vector- hat omega)) 2)
	for coefficient1 double-float = (/ (3vector-dot hat direction1) denominator)
	for coefficient2 double-float = (/ (3vector-dot hat direction2) denominator)
	do (setf (aref result (* index 2)) (list (aref locations index)		    ;phase at start of segment
						 (- coefficient1) (- coefficient2)) ;negatively for this phase
		 (aref result (1+ (* index 2))) (list (aref locations index) ;phase at end of segment
						      coefficient1 coefficient2)) ;positively for this phase
	finally (return result)))
	
;;exceptions is a list of (start-loc end-loc coefficientx coefficienty).  Returns
;;a list ((start-loc -coefficientx -coefficienty) (end-loc coefficientx coefficienty))
(defun exceptions-data (exceptions)
  (loop for (start-loc end-loc coefficientx coefficienty) in exceptions
	collect (list start-loc (- coefficientx) (- coefficienty))
	collect (list end-loc coefficientx coefficienty)))
		 

;;Returns arrays of locations x_i and values f1_i and f2_i for non-uniform FFT
;;Omega is the observation direction, direction1 and direction2 are the two perpendicular directions
;;If threshold is positive, exclude tangent vectors whose angle with Omega is less than threshold and
;;return data from them
(defun gravity-wave-data (hats sigmas omega direction1 direction2 threshold)
  (declare (simple-vector hats) (type (simple-array double-float (*)) sigmas)
	   (double-float threshold))
  (let* ((nn (length sigmas))
         (loci (gravity-wave-locations hats sigmas omega))
         (fvali1 (make-array nn :element-type 'double-float :initial-element 0.0))
         (fvali2 (make-array nn :element-type 'double-float :initial-element 0.0))
	 (exceptions nil))
    (declare (type (simple-array double-float (*)) loci fvali1 fvali2) (fixnum nn))
    ;;Now f_i
    (loop for index below nn
	  for next-index = (mod (1+ index) nn)
	  for hat = (aref hats index)
	  for denominator double-float = (/ (3vector-squared-length (3vector- hat omega)) 2)
	  for coefficient1 double-float = (/ (3vector-dot hat direction1) denominator)
	  for coefficient2 double-float = (/ (3vector-dot hat direction2) denominator)
	  do (cond ((and (plusp threshold) (< (spherical-angle hat omega) threshold)) ;Too close?
		    (format t "Exception: ~S at angle ~S~%" hat (spherical-angle hat omega))
		    (push (list (aref loci index)	   ;location at start of segment
				(aref loci next-index)	   ;location at end of segment
				coefficient1 coefficient2) ;a'_x/y / (1-Omega.a')
			  exceptions))
		   (t						 ;Normal case
		    (decf (aref fvali1 index) coefficient1)      ;negatively in this slot
		    (incf (aref fvali1 next-index) coefficient1) ;positively in next slot
		    (decf (aref fvali2 index) coefficient2)
		    (incf (aref fvali2 next-index) coefficient2)
		    )))
    (values loci fvali1 fvali2 exceptions)))

;;Return |I_perp^k|^2 and Im(I_x I_y^*) from gravity-wave with threshold, then exceptions, then
;;|I_perp^k|^2 Im(I_x I_y^*) including the excluded tangent vectors by hand
(defun gravity-wave-with-exceptions (hats sigmas omega n threshold)
  (check-sigmas sigmas)
  (multiple-value-bind (spectrumx spectrumy n exceptions) (gravity-wave-1 hats sigmas omega n threshold)
    (let ((original-spectrumx (copy-seq spectrumx))
	  (original-spectrumy (copy-seq spectrumy)))
      (multiple-value-bind (iperp ixy) (process-gravity-wave spectrumx spectrumy n)
	(loop for (start-loc end-loc coefficientx coefficienty) in exceptions ;Now modify spectra
	      do (loop for j from 1 below n
		       for jj = (* 2 j)
		       for start-phase = (* -2 pi j start-loc)
		       for end-phase = (* -2 pi j end-loc)
		       for re = (- (cos end-phase) (cos start-phase)) ;real part of the difference of exponentials
		       for im = (- (sin end-phase) (sin start-phase)) ;imaginary part of e^-()end - e^-()start
		       do
		       (incf (aref spectrumx jj) (* coefficientx re))
		       (incf (aref spectrumx (1+ jj)) (* coefficientx im))
		       (incf (aref spectrumy jj) (* coefficienty re))
		       (incf (aref spectrumy (1+ jj)) (* coefficienty im))))
	(multiple-value-bind (extended-iperp extended-ixy) (process-gravity-wave spectrumx spectrumy n)
	  (values iperp ixy exceptions extended-iperp extended-ixy original-spectrumx original-spectrumy spectrumx spectrumy))))))

(defun plot-exceptions (hats omega threshold)
  (let* ((n 100)
	 (circle (make-array n))
	 (close-hats nil)
	 (far-hats nil))
    (loop for hat across hats
	  collect (if (< (spherical-angle hat omega) threshold)
		      (push hat close-hats)
		    (push hat far-hats)))
    (multiple-value-bind (d1 d2) (two-perpendicular-vectors omega)
      (loop for index below n
	    do (setf (aref circle index)
		     (3vector+ (3vector-scale omega (cos threshold))
			       (3vector-scale d1 (* (sin threshold) (cos (/ (* 2 pi index) n))))
			       (3vector-scale d2 (* (sin threshold) (sin (/ (* 2 pi index) n))))))))
    (format t "~D far, ~D near~%" (length far-hats) (length close-hats))
    (print close-hats)
    (plot-tangent-vectors
     (list (list (coerce close-hats 'vector) "close hats" :points)
	   (list (coerce far-hats 'vector) "far hats" :points)
	   (list (make-array 1 :initial-element omega) "Omega" :points)
	   (list circle "threshold" :lines))
     :loop t :axes omega)))

;;This has the multiplication by n^(4/3)
(defun plot-gravitational-spectrum-1 (power &rest keys &key (bin-size 2) weighted &allow-other-keys)
  (let* ((count (length power))
	 (bins (ceiling (log (double-float count) bin-size)))
	 (data (make-array bins :initial-element 0.0)))
    (setq bin-size (exp (/ (log (double-float count)) bins))) ;Even them out
    (loop for i from 1 below count
	  do (incf (aref data (floor (log (double-float i) bin-size)))
		   (* (if weighted (expt i 4/3) 1) (aref power i))))
    (apply #'gnuplot 1 bins
	   #'(lambda (plot point)
	       (declare (ignore plot))
	       (and (numberp point)
		    (values (expt bin-size point) (aref data point))))
	   :logscale '(:x :y)
	   keys)))

;;Repeatedly increase N until the 1/n^2 fit to second half of the harmonics has normalized rms error no more than tolerance.  Then extrapolate.
(defun gravitational-power-1-guess (a-hats a-sigmas b-hats b-sigmas omega
					   start-n &key (max-n (expt 2 24)) (tolerance 0.10) (verbose t))
  (when verbose (format t ".") (force-output))
  (loop with n = start-n
	with error and additional
	for spectrum = (gravitational-spectrum-hats a-hats a-sigmas b-hats b-sigmas omega n)
	for harmonics = (length spectrum) ;Actual number returned
	for total = (loop for k below harmonics sum (aref spectrum k))
	do (multiple-value-setq (error additional) (fit-gravitational-power spectrum))
	do (format t "~D harmonics: sum ~S, fit ~S~%" harmonics total error)
	when (<= error tolerance)
;;	do (plot-gravitational-spectrum-1 spectrum :bin-size (expt 2 1/8) :title (format nil "~S" omega)) and
	return (+ total additional)
	do (setq n (* harmonics 2))
	when (> n max-n)
	do (when (>= harmonics max-n)	;Already tried maximum
	     (warn "Not trying to compute ~D harmonics in direction ~S, even though last fit error was ~S" n omega error)
;;	     (plot-gravitational-spectrum-1 spectrum :bin-size (expt 2 1/8) :title (format nil "~S" omega))
	     (return total))		;Extrapolation from a bad fit would be dangerous.  Just return total
	do (when verbose (format t "~36R+" (- (round (log n 2)) 10)) (force-output))
	))

;;Fit |I_perp|^2.  We expect it to go as f(n) = 1/n.  Thus every point n with corresponding spectrum y_n gives an
;;estimate beta = y_n/f(n).  To find beta we can just average these estimates.  Or we could weight the average in
;;various ways, for example to get least squares fits.  But that seems to me (kdo, 4/2020) to be undesirable.  If we do the traditional
;;least squares based on y_n = beta f(n), we give more weight to points that are further from the maximum frequency at which
;;we're going to extrapolate, because they have larger f.  If we to least squares based on beta = y/f, we give more weight
;;to outliers, which probably undesirable also.  So I did not weight them.
(defun fit-gravitational-spectrum (spectrum)
  (loop with n = (length spectrum)
	with half = (floor n 2)
	for index from half below n
	for betaj = (* (aref spectrum index) (expt index 2)) ;y_j/(1/j^2)
	sum betaj into total-beta
	finally (return (/ total-beta half)) ;Mean slope
	))

(defun test-fit-gravitational-spectrum (spectrum)
  (let ((beta (fit-gravitational-spectrum spectrum)))
    (format t "Beta = ~S~%" beta)
    (gnuplot 2 10
	     #'(lambda (plot point)
		 (unless (eq point :title)
		   (let ((n (round (* (+ 0.5 (/ point 20)) (length spectrum))))
			 (count (/ (length spectrum) 20.0)))
		     (ecase plot
		       (0 (values n  (/ (loop for k from n repeat count
					      sum (aref spectrum k))
					count)))
		       (1 (values n (/ beta n n)))))))
	     :styles '(:points :lines))))

;;Get last half of spectrum for fitting
(defun spectrum-last-half (spectrum &optional (slices 8))
  (loop with count = (length spectrum)
	with slice-length = (/ count slices 2)
	for slice from slices below (* 2 slices)
	collect (loop for index from (* slice slice-length)
		      repeat slice-length
		      sum (aref spectrum index))))
;;We expect that a spectrum from discrete points will eventually reach something proportional to n^-2
;;Fit to that spectrum and return the normalized rms residual and the amount to add to the sum of
;;harmonics to extrapolate the fit to infinity.
(defun fit-gravitational-power (spectrum &optional (slices 8) plot)
  (loop with data = (spectrum-last-half spectrum slices)
	for n from (+ slices 0.5)
	for x = (expt n -2)		;Model x
	for y in data			;power observed.  Model y = beta*x and find beta. 
	;;sum x into sx
	sum y into sy
	sum (* x x) into sxx
	sum (* x y) into sxy	
	sum (* y y) into syy
	finally
	(let ((slope (/ sxy sxx))	;slope in model is sxy/sxx
	      ;;total square error is sxx-sxy^2/sxx.  For normalized rms error, we divide by number of samples, take the square root
	      ;;and divide by the average y
	      (error (/ (sqrt (/ (- syy (/ (expt sxy 2) sxx)) slices))
			(/ sy slices))))
	  (when plot
	    (gnuplot 2 slices
		     #'(lambda (plot point)
			 (if (eq point :title) (nth plot '("data" "1/n^2 model"))
			   (let ((n (+ slices 0.5 point)))
			     (if (plusp plot)
				 (values n (* (expt n -2) slope))
			       (values n (nth point data))))))
		     :styles :linespoints))
	  (return (values error
			  ;;By model, power in slice j is slope/(slices+j+0.5)^2, with j=0..slices-1
			  ;;Thus remaining sum over uncomputed slices would be sum_{k=0}^infty slope/(2*slices+k+0.5)^2 = slope psi'(2*slices+0.5)
			  ;;where psi' is the trigamma function.
			  ;;Another possibility would be to treat this as an integral and just double the second half of the harmonics
			  ;;because int_N^2N 1/n^2 = int_2N^infty 1/n^2.
			  (* slope (gsl:psi-n 1 (+ (* 2 slices) 0.5))))))))

;;Check that binning I and J separately and then multiplying gives essentially the same answer, i.e., 
;;that there are no detailed correlations between the two.
(defun plot-ij-binned-gravitational-spectrum-hats (a-hats a-sigmas b-hats b-sigmas omega n bin-size)
  (mirror-images (check-sigmas a-sigmas))
  (multiple-value-bind (iperp ixy)
      (gravitational-wave a-hats a-sigmas omega n)
    (multiple-value-bind (jperp jxy)
	(gravitational-wave b-hats b-sigmas omega n)
      (let* ((spectrum (spectrum-from-ij iperp ixy jperp jxy)) ;Conventional calculation
	     (power (bin-gravitational-spectrum spectrum (length spectrum) bin-size))
	     (scaled-i (make-array (length iperp)))
	     (scaled-j (make-array (length jperp))))
	(dotimes (index (length iperp))	;Multiply by harmonic first so it can be done individually
	  (setf (aref scaled-i index) (* index (aref iperp index)))
	  (setf (aref scaled-j index) (* index (aref jperp index))))
	(let* ((binned-i (bin-gravitational-spectrum scaled-i (length iperp) bin-size))
	       (binned-j (bin-gravitational-spectrum scaled-j (length jperp) bin-size))
	       (bins (length binned-j))
	       (ij-spectrum (make-array bins)))
	  ;;bin average of I^2J^2 may be approximated by averaging first and then squaring
	  ;;but since w euse sums, we must divide by number of items
	  (loop for bin below bins
		for count = (bin-harmonic-count bin-size bin)
		do (setf (aref ij-spectrum bin)
			 (if (plusp count)
			     (/ (* 8 pi (aref binned-i bin) (aref binned-j bin)) count)
			   0.0)))	;bin with no harmonics
	  (gnuplot 2 bins #'(lambda (plot bin)
			      (if (eq bin :title) (nth plot '("conventional" "i, j binned separately"))
				(values (expt bin-size bin)
					(aref (ecase plot (0 power) (1 ij-spectrum)) bin))))
		   :styles :lines :logscale :y))))))

;This function creates black-holes in random position with a given radius and store them in 
;blackholes.dat 
(defun sort-bhs-working ()
   (let* ((stream (open "blackholes.dat" :direction :output :if-does-not-exist :create
			:if-exists :supersede))
	  (center (make-zero-3vector))
	  (size 0.0d0) 
	  (bh (make-blackhole :center center :size size)))
     (loop for i below *bh-number* 
	   do (setf center (make-3vector 0.0d0 0.0d0 0.0d0)) 
	    do (setf size 1.0)   
	    do (setf bh (make-blackhole :center center :size size)) 
	    do (write bh :readably t :stream stream))
     (close stream))) 

(defun sort-bhs-working2 () 
  (let* ((stream (open "blackholes.dat" :direction :output :if-does-not-exist :create
		       :if-exists :supersede)) 
	 (center (make-zero-3vector))
	 (size 1.0d0)  
	 (xp 0.0d0) 
	 (yp 0.0d0)
	 (zp 0.0d0)
	 (pmax (job-slice-coordinate-maximum (current-time)))
	 (pmin (job-slice-coordinate-minimum (current-time))) 
	 (dp (/ (- pmax pmin) 10.0)) 
	 (bhn 0)
	 (bh (make-blackhole :center center :size size))) 
    (loop
     do (setf xp (+ (* (random 10d0) dp) pmin))
     do (setf yp (+ (* (random 10d0) dp) pmin))
     do (setf zp (+ (* (random 10d0) dp) pmin))
      do (if (point-mine (make-4vector xp yp zp (current-time)))
	     (progn
	       (setf bhn (+ bhn 1)) 
	       (setf bh (make-blackhole :center (make-3vector xp yp zp) :size size))
	       (write bh :readably t :stream stream))) 
      until (eq bhn *bh-number*))  
     (close stream)))=======

;;With debugging statements and offset future for testing testing whether solution is indeed optimal
(defun find-gravitational-rotation (a-hats a-dsigmas b-hats b-dsigmas &key (offset-a zero-3vector))
  (mirror-image-let* ((length (nomirror (total-sigma a-dsigmas)))
		      (n-a 2);; (length a-hats))
		      (d-a (make-array n-a))
		      (d-a-rot (make-array n-a))
		      (total-a-rot (make-zero-3vector))
		      (m-a (make-array '(3 3) :element-type 'double-float :initial-element 0.0))
		      a-theta
		      theta)
    (mirror-images			;Compute all segment changes
     (thread-dispatch n-a *threads*
       #'(lambda (iter-a)
	   (with-local-resources
	     (let ((d-a-prime (a-segment-change a-hats a-dsigmas b-hats b-dsigmas iter-a))) ;rate of change of A'
	       (setf (aref d-a iter-a) d-a-prime)
	       (setf (aref d-a-rot iter-a) (3vector- d-a-prime ;Spatial part
						     (3vector-scale (aref a-hats iter-a) (3vector-t d-a-prime))))))))
       (dotimes (i 3)
	 (setf (aref m-a i i) (loop for dsigma across a-dsigmas repeat n-a sum dsigma))) ;; length))
       (loop for hat across a-hats repeat n-a
	     for dsigma across a-dsigmas
	     for rot across d-a-rot
	     do (dotimes (i 3)
		  (dotimes (j 3)
		    (decf (aref m-a i j) (* (3vector-component hat i) (3vector-component hat j)
					    dsigma))))			    ;Weighted sum
	     do (3vector-incf total-a-rot (3vector-scale (3vector-cross-product hat rot) dsigma)) ;Total A'_rot
	     (print dsigma))
       (setq a-theta (linear-solve m-a total-a-rot)))
    (loop for i below n-a
	  do (print (3vector-cross-product (aref a-hats i) (aref d-a-rot i))))
    (print a-theta)
;;    (terpri)
;;    (print total-a-rot)
;;    (print (3vector-scale total-a-rot (/ (loop for dsigma across a-dsigmas repeat n-a sum dsigma)))))
   (terpri)    (terpri)
    (setq theta (linear-solve (matrix+ m-a m-b) (3vector+ total-a-rot total-b-rot))) ;Best Theta w/ both
    (3vector-incf a-theta offset-a)
    (mirror-image-let
	((error-a
	  (loop for hat across a-hats repeat n-a
		for dsigma across a-dsigmas
		for rot across d-a-rot
		;;weighted average of distance from prediction
		sum (* dsigma (3vector-squared-length (3vector- rot (3vector-cross-product a-theta hat)))) into error
		sum (* dsigma (3vector-squared-length rot)) into total
		finally (return (/ error total))))) ;Fraction of weighted total not predicted by rotation
      (values a-theta b-theta theta error-a error-b))))

;;This version computes the error of the rotation approximation discounting the most rapidly moving 10%
;;of the segments
(defun find-gravitational-rotation (a-hats a-dsigmas b-hats b-dsigmas)
  (declare (optimize debug))
  (mirror-image-let* ((length (nomirror (total-sigma a-dsigmas)))
		      (n-a (length a-hats))
		      (d-a (make-array n-a))
		      (d-a-rot (make-array n-a))
		      (total-a-rot (make-zero-3vector))
		      (m-a (make-array '(3 3) :element-type 'double-float :initial-element 0.0))
		      a-theta
		      theta)
    (mirror-images			;Compute all segment changes
     (thread-dispatch n-a *threads*
       #'(lambda (iter-a)
	   (with-local-resources
	     (let ((d-a-prime (a-segment-change a-hats a-dsigmas b-hats b-dsigmas iter-a))) ;rate of change of A'
	       (setf (aref d-a iter-a) d-a-prime)
	       (setf (aref d-a-rot iter-a) (3vector- d-a-prime ;Spatial part
						     (3vector-scale (aref a-hats iter-a) (3vector-t d-a-prime))))))))
     (dotimes (i 3)
       (setf (aref m-a i i) length))
     (loop for hat across a-hats
	   for dsigma across a-dsigmas
	   for rot across d-a-rot
	   do (dotimes (i 3)
		(dotimes (j 3)
		  (decf (aref m-a i j) (* (3vector-component hat i) (3vector-component hat j)
					  dsigma))))						   ;Weighted sum
	   do (3vector-incf total-a-rot (3vector-scale (3vector-cross-product hat rot) dsigma)))   ;Total A'_rot
     (setq a-theta (linear-solve m-a total-a-rot)))
    (setq theta (linear-solve (matrix+ m-a m-b) (3vector+ total-a-rot total-b-rot))) ;Best Theta w/ both
    (mirror-image-let (error-a len-a pos-len-a trimmed-error-a)
      (mirror-images
       (loop for hat across a-hats
	     for dsigma across a-dsigmas
	     for rot across d-a-rot
	     for d-a-prime across d-a
	     ;;total squared length of longitudinal changes
	     for len = (* dsigma (expt (4vector-t d-a-prime) 2))
	     for this-error =  (3vector-squared-length (3vector- rot (3vector-cross-product theta hat)))
	     sum len into len-change
	     when (plusp (4vector-t d-a-prime)) sum len into pos-len-change
	     ;;total squared length of spatial changes
	     sum (* dsigma (3vector-squared-length rot)) into space-change
	     ;;weighted average of distance from prediction
	     sum (* dsigma this-error) into error
	     collect (list dsigma this-error) into error-list
	     finally (setq error-a (/ error space-change) ;Fraction of weighted total not predicted by rotation
			   len-a (/ len-change (+ len-change space-change))
			   pos-len-a (/ pos-len-change (+ len-change space-change))
			   trimmed-error-a (/ (loop for (dsigma error) in (nthcdr (round (length error-list) 10)
									       (sort error-list #'> :key #'second))
						    sum (* dsigma error))
					      space-change))
	     	     (format t "pos-len ~S len ~S space ~S~%" pos-len-change len-change space-change )))
      (values a-theta b-theta theta error-a error-b trimmed-error-a trimmed-error-b len-a len-b pos-len-a pos-len-b))))

;;Mostly redundant with total-hats-dsigmas
(defun loop-total-hats (hats dsigmas)
  (loop with total = (make-zero-4vector)
	for hat across hats
	for dsigma across dsigmas
	do (4vector-incf total (4vector-scale (3to4vector hat 1.0) dsigma))
	finally (return total)))


;;Code before using defstructs.  This computes some things that we turned out not to use.
(defun find-cusp-parameters-in-sigmas (a-hats a-sigmas b-hats b-sigmas)
  (let*((cusps (find-crossings-for-cusps-1 a-hats a-sigmas b-hats b-sigmas))
	(cusp-loc-info nil))
    (loop for cusp in cusps
	  do (destructuring-bind
		 (a1 a2 b1 b2 a-delta-sigma b-delta-sigma avg-a-dsigma avg-b-dsigma cusp-position i-a i-b) cusp
	       (let*((total-a-angle (spherical-angle a1 a2)) ;We compute the total spherical angle betwen a1 and a2
		     (total-b-angle (spherical-angle b1 b2))
		     (angle-cusp-a1 (spherical-angle a1 cusp-position)) ;Compute the angle between the cusp and a1
		     (angle-cusp-b1 (spherical-angle b1 cusp-position))
		     (sigma-a1-to-cusp (* a-delta-sigma (/ angle-cusp-a1 total-a-angle)))
					;Compute the amount of sigma proportial to the angular distance
		     (sigma-cusp-to-a2 (- a-delta-sigma sigma-a1-to-cusp))
		     (sigma-b1-to-cusp (* b-delta-sigma (/ angle-cusp-b1 total-b-angle)))
		     (sigma-cusp-to-b2 (- b-delta-sigma sigma-b1-to-cusp))
		     (percent-into-segment-a (/ sigma-a1-to-cusp (+ sigma-a1-to-cusp sigma-cusp-to-a2)))
		     (percent-into-segment-b (/ sigma-b1-to-cusp (+ sigma-b1-to-cusp sigma-cusp-to-b2)))
		     (a-second-derivative (* (/ (average-total-sigma a-sigmas b-sigmas) (* 2.0 pi))
					     (/ total-a-angle avg-a-dsigma)))
					;We evaluate the second derivative by taking the average before and after the
					;cusp
		     (b-second-derivative (* (/ (average-total-sigma a-sigmas b-sigmas) (* 2.0 pi))
					     (/ total-b-angle avg-b-dsigma))))
		 (push (list i-a percent-into-segment-a i-b percent-into-segment-b
			     sigma-a1-to-cusp sigma-cusp-to-a2 sigma-b1-to-cusp sigma-cusp-to-b2
			     total-a-angle total-b-angle a-second-derivative b-second-derivative cusp-position)
		       cusp-loc-info))))
    cusp-loc-info))

;;This is the version with splitting by creation time
(defun plot-ab (diamond &rest keys &key count skip
			smooth		;Not implemented any more
			&allow-other-keys)
  (when smooth
    (error "Smoothing is no longer implemented in PLOT-AB"))
  (multiple-value-bind (a-hats a-dsigmas a-created)
      (get-a-data-dsigmas diamond :count count :skip skip)
    (multiple-value-bind (b-hats b-dsigmas b-created)
	(get-b-data-dsigmas diamond :count count :skip skip)
      (apply #'plot-ab-1 a-hats a-dsigmas b-hats b-dsigmas :a-created a-created :b-created b-created keys))))

;;This is the version with splitting by creation time
(defun plot-ab-1 (a-hats a-dsigmas b-hats b-dsigmas
			 &rest keys
			 &key
			 a-created b-created
			 creation-threshold ;Flag new vs. old kinks at this threshold
			 interpolate
			 loop
			 (style :lines)
			 &allow-other-keys)
  (when interpolate			;Draw curved lines
    (when (eq style :circle) (error ":style :circle and :interpolate are not compatible"))
    (mirror-images (setq a-hats (interpolate-hats a-hats :split-count interpolate))))
  (apply #'plot-tangent-vectors
	 (if creation-threshold 
	     (multiple-value-bind (a-old a-new)
		 (split-by-creation-time a-hats a-created creation-threshold :loop loop)
	       (multiple-value-bind (b-old b-new)
		   (split-by-creation-time b-hats b-created creation-threshold :loop loop)
		 (list (list a-old "A old" (plot-ab-style style nil nil))
		       (list a-new "A new" (plot-ab-style style nil t))
		       (list b-old "B old" (plot-ab-style style t nil))
		       (list b-new "B new" (plot-ab-style style t t)))))
	   (mirror-image-let ((a-hats-data (if (eq style :circle) (hats-circle-data a-hats a-dsigmas)
					     a-hats)))
	     (list (list a-hats-data "A" style)
		   (list b-hats-data "B" style))))
	 :loop t
	 keys))

;;Test for fraction of power from cross term
(defvar *ignore-gravitational-radiation-cross-term* nil)

(defun process-gravitational-wave (wavex wavey n)
  (declare (type (simple-array double-float (*)) wavex wavey))
  (let ((perp2spec (make-array n :element-type 'double-float))
	(xyspec (make-array n :element-type 'double-float)))
    (setf (aref perp2spec 0) 0.0
	  (aref xyspec 0) 0.0)
    (loop for j from 1 below n
	  for jj = (* 2 j)
	  do (setf (aref perp2spec j)	;find Fourier spectra for |I_perp|^2 (or J) 
		   (/ (+ (expt (aref wavex jj) 2) (expt (aref wavex (1+ jj)) 2)
			 (expt (aref wavey jj) 2) (expt (aref wavey (1+ jj)) 2))
		      4 pi pi j j))
	  ;;find Fourier spectra for Im(I_xI_y^*) (or J)
	  unless *ignore-gravitational-radiation-cross-term*
	  do (setf (aref xyspec j)
		   (/ (- (* (aref wavex jj) (aref wavey (1+ jj)))
			 (* (aref wavex (1+ jj)) (aref wavey jj))) 4 pi pi j j)
		   ))
    (values perp2spec xyspec)))
