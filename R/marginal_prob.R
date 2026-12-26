# Average a logistic probability over a normal random intercept: the integral of plogis(eta + b) over b ~ Normal(0, sd^2).
# A logistic mixed model gives the probability for one person. This turns it into the probability averaged over all
# persons, which is what a population-averaged model such as a GEE describes.
# eta: linear predictor for a person whose random intercept is zero (may be a vector).
# sd : standard deviation of the random intercept, one value or a vector as long as eta.
marginal_prob <- function(eta, sd) {
  if (!is.numeric(eta) || !is.numeric(sd)) {
    stop("`eta` and `sd` must be numeric.")
  }
  if (length(sd) != 1L && length(sd) != length(eta)) {
    stop("`sd` must have length 1 or the length of `eta`.")
  }
  if (anyNA(sd) || any(sd < 0)) {
    stop("`sd` must be non-negative and not missing.")
  }
  sd <- rep_len(sd, length(eta))
  one <- function(e, s) {
    if (is.na(e)) {
      return(NA_real_)
    }
    if (s == 0) {
      return(stats::plogis(e))
    }
    stats::integrate(
      function(z) stats::plogis(e + s * z) * stats::dnorm(z),
      lower = -10, upper = 10, rel.tol = 1e-10, subdivisions = 500L
    )$value
  }
  out <- mapply(one, eta, sd)
  if (length(out) == 0L) numeric(0) else unname(out)
}
