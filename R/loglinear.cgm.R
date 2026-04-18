source ("R/cgm.xy.R")
source ("R/loglinear.R")

#############################################################################
# Routines that return augmented versions of joints of CGMs based on loglinear models.
#
# Triple: Augments the triple interaction associated with a canonical parameterization.
# Quad:   Augments the quadratic term associated with a polynomical parameterization.
# Multi:  Augments the multiplicative term associated with a multiplicative parameterization.
#         (Multiplicative term is the square of the number of features present.)
#############################################################################

equal.within.tol = function (r1, r2) { abs (r1 - r2) < 1e-12 }
xyz.llw.canonical.names      = names (canonical.loglinear.weights.of.joint  (joint.cgm.ic2e1.xyz (.5, .5, .5)))
xyz.llw.polynomial.names     = names (polynomial.loglinear.weights.of.joint (joint.cgm.ic2e1.xyz (.5, .5, .5)))
xyz.llw.multiplicative.names = names (multi.loglinear.weights.of.joint      (joint.cgm.ic2e1.xyz (.5, .5, .5)))

#############################################################################
# Cgms with added triple.
#############################################################################
#' @export
llw.w.triple   = function (llw, triple) {
  llw ["x:y:z"] = llw ["x:y:z"] + triple
  llw
}

#' @export
j.w.triple.llw = function (j, quad)
  llw.w.quad (canonical.loglinear.weights.of.joint (j), triple)

#' @export
joint.cgm.c1e2.w.triple  = function (c, m, b, triple)
  joint.via.canonical.loglinear.weights (j.w.triple.llw (joint.cgm.c1e2.xyz  (c, m, b), triple))
#' @export
joint.cgm.ic2e1.w.triple = function (c, m, b, triple)
  joint.via.canonical.loglinear.weights (j.w.triple.llw (joint.cgm.ic2e1.xyz (c, m, b), triple))

#############################################################################
# Cgms with added quadratic term
#############################################################################
#' @export
llw.w.quad = function (llw, q) {
  llw ["v2"] = llw ["v2"] + q
  llw
}

#' @export
j.w.quad.llw = function (j, q)
  llw.w.quad (polynomial.loglinear.weights.of.joint (j), q)

#' @export
joint.cgm.c1e2.w.quad  = function (c, m, b, q)
  joint.via.polynomial.loglinear.weights (j.w.quad.llw (joint.cgm.c1e2.xyz  (c, m, b), q))
#' @export
joint.cgm.ic2e1.w.quad = function (c, m, b, q)
  joint.via.polynomial.loglinear.weights (j.w.quad.llw (joint.cgm.ic2e1.xyz (c, m, b), q))

#############################################################################
# Cgms with added multiplicative term
#############################################################################
#' @export
llw.w.multi   = function (llw, multi) {
  llw ["multi"] = llw ["multi"] + multi
  llw
}

#' @export
j.w.multi.llw = function (j, multi)
  llw.w.multi (multi.loglinear.weights.of.joint (j), multi)

#' @export
joint.cgm.c1e2.w.multi  = function (c, m, b, multi)
  joint.via.multiplicative.loglinear.weights (j.w.multi.llw (joint.cgm.c1e2.xyz (c, m, b), multi))
#' @export
joint.cgm.ic2e1.w.multi = function (c, m, b, multi)
  joint.via.multiplicative.loglinear.weights (j.w.multi.llw (joint.cgm.ic2e1.xyz (c, m, b), multi))

#############################################################################
# Cgms with added multiplicative AND quad term
#############################################################################
#' @export
c1e2.cgm.w.multi.quad.llw  = function (c, m, b, multi, quad) {
  j = joint.via.polynomial.loglinear.weights (c1e2.cgm.w.quad.llw (c, m, b, quad))
  j.w.multi.llw (j, multi)
}

#' @export
joint.cgm.c1e2.w.multi.quad = function (c, m, b, multi, quad)
  joint.via.multiplicative.loglinear.weights (c1e2.cgm.w.multi.quad.llw (c, m, b, multi, quad))

# CGMS with llw terms AND "data" (expressesed as llw's).
#' @export
posterior.llw = function (model.llw, data.llw, w)
  data.llw * w + model.llw * (1 - w)

#' @export
c1e2.cgm.w.triple.posterior.llw = function (c, m, b, triple, data.llw, w)
  posterior.llw (c1e2.cgm.w.triple.llw (c, m, b, triple), data.llw, w)
#' @export
ic2e1.cgm.w.triple.posterior.llw = function (c, m, b, triple, data.llw, w)
  posterior.llw (ic2e1.cgm.w.triple.llw (c, m, b, triple), data.llw, w)
#' @export
c1e2.cgm.w.quad.posterior.llw = function (c, m, b, quad, data.llw, w)
  posterior.llw (c1e2.cgm.w.quad.llw (c, m, b, quad), data.llw, w)
#' @export
ic2e1.cgm.w.quad.posterior.llw = function (c, m, b, quad, data.llw, w)
  posterior.llw (ic2e1.cgm.w.quad.llw (c, m, b, quad), data.llw, w)
#' @export
c1e2.cgm.w.multi.posterior.llw = function (c, m, b, multi, data.llw, w)
  posterior.llw (c1e2.cgm.w.multi.llw (c, m, b, multi), data.llw, w)
#' @export
ic2e1.cgm.w.multi.posterior.llw = function (c, m, b, multi, data.llw, w)
  posterior.llw (ic2e1.cgm.w.multi.llw (c, m, b, multi), data.llw, w)

