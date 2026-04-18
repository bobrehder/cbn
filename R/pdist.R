#' @export
init.beta.pdist      = function (n, mean) { d = list (n = n, m = mean); update.beta.pdist.ab (d) }
#' @export
update.beta.pdist.ab = function (d) { d$alpha = d$n * d$m; d$beta  = d$n - d$alpha; d }
#' @export
update.beta.pdist    = function (d, data.mean, data.n) {
  new.n = d$n + data.n
  d$m = ifelse (new.n > 0, (d$m * d$n + data.mean * data.n) / new.n, .5)
  d$n = new.n
  update.beta.pdist.ab (d)
}

#' @export
pdist.image = function (d) {
  if (is.numeric (d)) { cat (d) }
  else { paste ("m =", format (d$m, digits = 4), "n =", d$n, "alpha =", d$alpha, "beta =", d$beta) }
}

#' @export
pdist.short.image = function (d) {
  if (is.numeric (d)) { cat (d) }
  else { paste ('m =', format (d$m, digits = 4), 'n =', d$n) }
}

#' @export
multi.pdist.image = function (ds) {
  s = c ()
  for (di in 1:length(ds)) {
    s = paste (s, pdist.short.image (ds [[di]]))
    if (di != length(ds)) s = paste (s, '/')
  }
  s
}

#' @export
rmultinom.k = function (n, d) {
  multi.sample = rmultinom (n, 1, d)
  k.sample = c (); for (i in 1:n) { k.sample = c (k.sample, which (multi.sample [, i] == 1)) }
  k.sample
}

# Return sample from pdist.
#' @export
pdist.sample = function (d, n) {
  if (is.numeric (d)) {d
    # Distribution represented as histogram.
    sample = rmultinom.k (n, d)
    # Convert "category" to probability.
    sample = (sample - 1) / (length (d) - 1)
  }
  else {
    # Distribution represented as beta distribution.
    sample = rbeta (n, d$alpha, d$beta)
  }
  sample
}

# Return sample from multivariate pdist.
#' @export
mv.pdist.sample = function (d, n) {
  if (is.numeric (d)) {
    # Multivariate distribution represented as histogram over all parameters.
    multi.sample = rmultinom (n, 1, d)
    mvsample = matrix (nrow = n, ncol = length (dim (d)))
    for (s in 1:n) {
      one.sample = multi.sample [, s]; dim (one.sample) = dim (d)
      mvsample [s, ] = which (one.sample == 1, arr.ind = TRUE)
    }
    # Convert array indices associated with each sample to probabilities.
    for (p in 1:ncol (mvsample)) { mvsample [, p] = (mvsample [, p] - 1) / (dim (d)[p] - 1) }
  }
  else {
    # Multivariate distribution represented as list of independent distributions.
    sample.list = list ()
    for (i in 1:length (d)) { sample.list = c (sample.list, list (pdist.sample (d [[i]], n))) }
    mvsample = matrix (nrow = n, ncol = length (d))
    for (s in 1:n) { for (i in 1:length (d)) { mvsample [s, i] = sample.list [[i]][s] } }
  }
  mvsample
}

