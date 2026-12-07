#' Estimate a mixture's log marginal likelihood using Nobile's identity
#'
#' Recover the log marginal likelihood for a mixture with G components from
#' the model with the last component removed. The smaller model must use the
#' corresponding prior on the retained components.
#'
#' @param logZhatGminus1 Estimated natural log marginal likelihood for the
#'   model with G - 1 components.
#' @param p0hat_value Estimated posterior probability that the last component
#'   is empty, on the probability scale, greater than zero and at most one.
#'   With exchangeable components, it can be estimated by averaging the
#'   fraction of empty components over posterior allocation draws.
#' @param G Number of components in the larger model. Supply the length of
#'   \code{dirichlet_vec}.
#' @param dirichlet_vec Positive Dirichlet shapes for the G mixture weights,
#'   with the shape of the component being removed in the last position.
#' @param n Number of observations allocated to the mixture components.
#'
#' @details Let \eqn{A} be the sum of all Dirichlet shapes and \eqn{B} the
#'   sum after dropping the last shape. The prior probability that the last
#'   component is empty is \eqn{q_0 = \prod_{i=0}^{n-1}(B+i)/(A+i)}.
#'   The function evaluates this on the log scale using log gamma values.
#' @return Estimated natural log marginal likelihood for the G-component
#'   model, \eqn{\log Z_G = \log Z_{G-1} + \log q_0 - \log \hat p_0}.
#'
#' @examples
#' # Four-component Swiss banknote example from Metodiev et al. (2025)
#' compute_nobile_identity(logZhatGminus1 = -909.49, p0hat_value = 1/4,
#'                         G = 4, dirichlet_vec = rep(1, 4), n = 200)
#'
#' @references Nobile, A. (2004).  On the posterior distribution of the number
#' of components in a finite mixture. The Annals of Statistics 32(5), 2044–2073.
#'
#' Nobile, A. (2007). Bayesian finite mixtures: a note on prior specification
#' and posterior computation.arXiv preprint arXiv:0711.0458.
#'
#' Martin Metodiev, Nicholas J. Irons, Marie Perrot-Dockès,
#' Pierre Latouche, Adrian E. Raftery. "Easily Computed Marginal Likelihoods
#' for Multivariate Mixture Models Using the THAMES Estimator."
#' arXiv preprint arXiv:2504.21812.
#'
#' @export
compute_nobile_identity =
  function(logZhatGminus1,p0hat_value,G,dirichlet_vec,n){
    return(lgamma(sum(dirichlet_vec))+
           lgamma(n+sum(dirichlet_vec[-length(dirichlet_vec)]))-
           lgamma(sum(dirichlet_vec[-length(dirichlet_vec)]))-
           lgamma(n+sum(dirichlet_vec))+
           logZhatGminus1-
           log(p0hat_value))
}
