#' Estimate Inverse-Gamma Priors for BPP
#'
#' Calculates the parameters of inverse-gamma prior distributions for
#' theta (population mutation rate) and tau (divergence time) in BPP.
#' The prior parameters are calibrated using expected sequence divergence,
#' the number of SNPs, the number of individuals, sequence length, and
#' substitution rate.
#'
#' @param SNPs Numeric value specifying the number of SNPs observed between
#'   two sequences or in the dataset used to estimate expected genetic
#'   divergence.
#' @param n.ind Numeric value specifying the number of individuals used
#'   to calculate the expected number of mutations between two random
#'   sequences.
#' @param bp Numeric value specifying the total number of base pairs
#'   considered in the analysis.
#' @param substitution.rate Numeric value specifying the substitution
#'   rate per site per unit of time, used to estimate expected sequence
#'   divergence for the tau prior.
#' @param alpha.theta Numeric value specifying the shape parameter of the
#'   inverse-gamma prior for theta. Defaults to \code{3}.
#' @param alpha.tau Numeric value specifying the shape parameter of the
#'   inverse-gamma prior for tau. Defaults to \code{alpha.theta}.
#'
#' @return A list containing two character strings formatted for use in
#'   a BPP control file:
#'   \itemize{
#'     \item \code{thetaprior}: Inverse-gamma prior specification for theta.
#'     \item \code{tauprior}: Inverse-gamma prior specification for tau.
#'   }
#'
#' @details
#' The theta prior is estimated from the expected sequence divergence,
#' calculated as the number of SNPs divided by the number of individuals
#' and the total number of base pairs:
#'
#' \deqn{divergence = \frac{SNPs}{n.ind \times bp}}
#'
#' The inverse-gamma scale parameter for theta is calculated as:
#'
#' \deqn{\beta_{\theta} = (\alpha_{\theta}-1) \times divergence}
#'
#' The tau prior is estimated from the expected sequence divergence
#' associated with the substitution rate and divergence time:
#'
#' \deqn{div = substitution.rate \times time.divergence}
#'
#' The inverse-gamma scale parameter for tau is calculated as:
#'
#' \deqn{\beta_{\tau} = div \times (\alpha_{\tau}-1)}
#'
#' The resulting prior specifications follow the BPP format:
#' \code{invgamma alpha beta}.
#'
#' @examples
#' \dontrun{
#' priors <- estimate.bpp.priors(
#'   SNPs = 150,
#'   n.ind = 20,
#'   bp = 10000,
#'   substitution.rate = 1e-8,
#'   alpha.theta = 3
#' )
#' }
#'
#' @export
estimate.bpp.priors <- function(SNPs, n.ind, bp, substitution.rate, alpha.theta=3, alpha.tau=alpha.theta){
  # theta
  mut<-SNPs/n.ind # expected mutation for two random sequences
  divergence <- mut/bp # correct bp length and get proportion of seq divergence
  theta.beta <- (alpha.theta-1)*divergence # get beta parameter to center mean distribution in divergence
  
  #tau
  div <- substitution.rate*time.divergence # expected proportion of divergence in two seq given a time parameter
  beta.tau <- div*(alpha.tau-1) # get beta parameter to center mean distribution in expected divergence
  result <- list(paste("thetaprior = invgamma", alpha.theta, theta.beta), 
                 paste("tauprior = invgamma", alpha.tau, beta.tau))
  return(result)
}

