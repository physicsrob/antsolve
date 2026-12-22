# A withheld radius for the magnetic response

Use the four [circular turns](circle.csv) to study the discrepancy
under a uniform voltage rise. Reserve a new major radius of **2.5
times the outer radius** to check a prediction. Its local curvature
lies between those of the 2 and 3 controls. This is interpolation in
one geometric parameter. The material and drive are unchanged.

Keep the 0.3175 mm metal radius, 1.8542 mm outer radius,
$\epsilon_r=2.3-j0.01$ and electrical radius 0.08999. For the new
radius only the [bare data and derivative at air](source.csv) are
available before making the prediction. Use the bare impedance and
the first two cosine harmonics of the metal current. Use the
derivative at air only to check the calculation of what the
projected operator already retains.

[Predict](predict.py) the increments to complex impedance and
dissipated power at 1 A for each radius. Integrate the vacuum
equation through the proposed wall in 48 log-radius steps using
angular orders 0 to 2 and 48 angular points. Include the mean
straight-cylinder polarization self-reaction at second order in
material contrast. Keep the straight profile and curvature increments
separate. Double the step count and independently retain orders
through 4 to assess sensitivity. Keep the original grid for scoring.

Once the code and predictions are recorded, evaluate the coated turn
at the reserved radius. Use the [same independent field calculation
and routed method](circle.py) and both resolutions. Compare both
complex coating shift and dielectric heat at 1 V. Use the matching
bare impedance for each method. For the trial, add both increments to
the routed solution and normalize heat with the new impedance.
A useful result will bring **each relative discrepancy below 0.25%**
on the reserved radius. Also report the effect of the curvature
increment alone. No coefficient depends on matching a measured
impedance or a discrepancy in the field calculations.
