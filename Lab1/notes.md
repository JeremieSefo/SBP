## Increasing order of accuracy (with m=50)
Error decreases, solution looks more accurate with increasing order
Still oscillations, but they decrease

## Increasing m for given order of accuracy
Error decreases efficiently

## For 2nd, 6th and 12th, what does m need to be for L2E < 0.001
Less grid points required for higher order (convergence rate)

----

## Artificial diffusion, with vs without
With - less noise. Resolves better, becomes smooth.

## Increasing m
Good, improves

## Increasing order
Improves

----

## BCs
Boundary 1 and 2 wellposed
Beta = +1 - lots of oscillations
Beta = +2 - quite chaotic
Beta = -1 - solution is zero
Beta = -2 - solution is well-behaved

BC 4 - lots of oscillations

## What happens when εr > 1?
Increase in oscillations compare to eps_r = 1
## What happens when εr < 1 (but still positive)?
Less oscillations, one oscillation at same place
## Compare the results SBP operators of orders 2 and 6 when εr = 5 and m = 200. What are your observations?
Less oscillation with higher order. Error in transmission coeff does not improve though
## What happens when you increase the number of grid intervals m for a given finite difference stencil? Does the numerical approximation improve?
Increasing m does not seem to decrease the reflection error.
## What happens when you increase the order of accuracy for a given resolution (m) , does the numerical approximation improve?
Same as m

----
order 6, m = 100, eps = 5
## What happens to the solution when you choose non-reflecting boundary conditions?
Solution doesn't bounce (goes out of screen)
## What happens when ε2 > 1?
The waves travel slower slower in medium 2, and the amplitude seems to be the same as before the wave hit medium 2
## What happens when ε2 < 1 (but still positive)
The waves travel faster in medium 2, and the amplitude i vague