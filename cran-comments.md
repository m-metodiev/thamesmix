## Update from thamesmix 0.1.4 to 0.1.5

This patch corrects the prior probability of an empty component in
compute_nobile_identity(). The log-gamma term now uses the sum of the
Dirichlet shapes of the retained components. The help page clarifies that
the function takes and returns log marginal likelihoods and that its
empty-component probability is supplied on the ordinary probability scale.
The public interface, dependencies and license are unchanged.

## Check results

* macOS arm64, R 4.6.2: R CMD check --as-cran on the source tarball
  completed with 0 errors, 0 warnings and 0 notes, including examples,
  vignette rebuilding and both manual formats.
* Independently enumerated allocations in ten small Bernoulli mixtures
  with two through six components and equal or unequal Dirichlet shapes.
  All log marginal likelihoods agreed within 1e-12.
* The CRAN source index listed no reverse dependencies on 2026-12-07,
  including Suggests and Enhances.
* Submitted the same tarball to Win-builder for Windows R-devel on
  2026-12-07. The result is pending.
