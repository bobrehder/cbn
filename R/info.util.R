#library(gRain)
#library(reshape)

#' @export
f.entropy = function (j) {
  entropy (integrate.over (j, "cat"))
}

#' @export
entropies = function (j) {
  list (obj = entropy (j), cat = var.entropy (j, "cat"), f = f.entropy (j))
}

#' @export
f.info.gain = function (j, var, val) {
  f.entropy (j) - f.entropy (conditionalize (j, var, val))
}

#' @export
info.gains = function (j, var, val) {
  list (obj = info.gain     (j, var, val),
        cat = var.info.gain (j, "cat", var, val),
        f   = f.info.gain   (j, var, val))
}

#' @export
expected.f.info.gain = function (j, var) {
  p = marginal (j, var)
  f.info.gain (j, var, 1) * p + f.info.gain (j, var, 0) * (1 - p)
}

#' @export
expected.info.gains = function (j, var) {
  list (obj   = expected.info.gain     (j, var),
        cat   = expected.var.info.gain (j, "cat", var),
        f     = expected.f.info.gain   (j, var),
        diag  = expected.f.diagnosticity (j, var),
        d10   = expected.f.log10.diagnosticity (j, var),
        pgc   = expected.prob.gain.cat (j, var),
        pgf   = expected.prob.gain.features (j, var),
        pga   = expected.prob.gain.all (j, var),
        pgfb  = expected.prob.gain.features.biased (j, var),
        pgab  = expected.prob.gain.all.biased (j, var))
}




