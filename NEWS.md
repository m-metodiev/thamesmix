# thamesmix 0.1.5

* Corrected the prior probability of an empty component in
  `compute_nobile_identity()`. The calculation now sums the Dirichlet
  shapes of all components retained in the smaller model. This changes
  log marginal likelihood estimates when that sum differs from the shape
  of the removed component.

# thamesmix 0.1.4

## Patch
This is a patch. In this version I have removed the following bugs:

  -   a ** instead of a * was used in the calculation of the confidence 
      intervals, and the uncertainty due to the Monte Carlo sample had
      to be added as well.
