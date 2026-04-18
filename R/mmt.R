#library ("plyr")
#library ("reshape")
#library ('gtools')

########################################################################################
#######            Returns expected joint without sampling                       ######
########################################################################################
#' @export
joint.mmt.expected = function (j, initial.models, full.models, eps) {
  ps = rep (1e-10, nrow (j))
  ps[full.models] = ps[full.models] + eps
  ps[initial.models] = ps[initial.models] + (1 - eps)
  j$p = ps / sum (ps)
  j
}

full.models = function (j) 
  which (j$p > 0)

# One cause, one effect.
#' @export
joint.mmt.c1e1.expected = function (eps) {
  j = joint.cgm.c1e1 (.5, 1, .5)
  joint.mmt.expected (j, 4, full.models (j), eps)
}

# Common cause with two effects (with names = x, ya, and yb).
#' @export
joint.mmt.c1e2.xy.expected = function (eps) {
  j = joint.cgm.c1e2.xy (.5, 1, .5)
  joint.mmt.expected (j, 8, full.models (j), eps)
}

# Common effect with independent causes (with names = x, ya, and yb).
#' @export
joint.mmt.ic2e1.xy.expected = function (eps) {
  j = joint.cgm.ic2e1.xy (.5, 1, .5)
  joint.mmt.expected (j, c (4, 6, 8), full.models (j), eps)
}

