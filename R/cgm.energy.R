#############################################################################
# Returns standard cgm joint distributions enhanced with energy functions.
#
# Lky for ("leaky") functions add  energy functions for each triple of variables.
# Proto (for "dual prototype") add an energy function to the two prototypes (all 1s and all 000s)
#############################################################################
energy.function = function (j, evs, a) {
  j$p = 0
  for (ev in evs) { # For each energy function
    idx.1 = joint.idx (j, setNames (rep (1, length (ev)), ev))
    idx.0 = joint.idx (j, setNames (rep (0, length (ev)), ev))
    idx = idx = idx.1 | idx.0 # Pick out states involved in energy function.
    j[idx,]$p = j[idx,]$p + a
  }
  j
}

# Adds energy functions defined by evs, a list of variable name vectors.
#' @export
joint.w.energy = function (j, evs, a) {
  j$p = log (j$p) + energy.function (j, evs, a)$p
  j$p = exp (j$p)
  joint.normalized (j)
}

energy.lky.vars.c1e2 = list (c('c','ea','eb'))
#' @export
energy.lky.c1e2      = function (j, a) energy.function (j, energy.lky.vars.c1e2, a)
#' @export
joint.lky.c1e2       = function (c, m, b, a) joint.w.energy (joint.cgm.c1e2  (c, m, b), energy.lky.vars.c1e2, a)
#' @export
query.lky.c1e2.joint = function (j) joint.query.driver (j, q.cgm.c1e2)
#' @export
query.lky.c1e2       = function (c, m, b, a) { query.lky.c1e2.joint (joint.lky.c1e2 (c, m, b, a)) }

#' @export
joint.lky.ic2e1 = function (c, m, b, a) joint.w.energy (joint.cgm.ic2e1 (c, m, b), list (c('ca','cb','e')), a)
#' @export
query.lky.ic2e1.joint = function (j) joint.query.driver (j, q.cgm.c2e1)
#' @export
query.lky.ic2e1       = function (c, m, b, a) { query.lky.ic2e1.joint (joint.lky.ic2e1 (c, m, b, a)) }

energy.lky.vars.122 = list (c('x','ya','yb'), c('x','ya','za'), c('x','yb','zb'))
#' @export
energy.lky.122      = function (j, a) energy.function (j, energy.lky.vars.122, a)
#' @export
joint.lky.122       = function (c, m, b, a) joint.w.energy (joint.cgm.122 (c, m, b), energy.lky.vars.122, a)
#' @export
query.lky.122.joint = function (j) joint.query.driver (j, q.cgm.122)
#' @export
query.lky.122       = function (c, m, b, a) { query.lky.122.joint (joint.lky.122 (c, m, b, a)) }

#' @export
joint.lky.221       = function (c, m, b, a) joint.w.energy (joint.cgm.221   (c, m, b), list (c('x','ya','yb'),c('x','ya','za'),c('x','yb','zb')), a)
#' @export
query.lky.221.joint = function (j) joint.query.driver (j, q.cgm.221)
#' @export
query.lky.221       = function (c, m, b, a) { query.lky.221.joint (joint.lky.221 (c, m, b, a)) }

# Dual prototype model
#' @export
energy.proto = function (j, a) energy.function (j, list (joint.vs (j)), a)
#' @export
joint.proto = function (j, a) joint.w.energy (j, list (joint.vs (j)), a)

#' @export
joint.proto.c1e2  = joint.lky.c1e2
#' @export
query.proto.c1e2  = query.lky.c1e2

#' @export
joint.proto.ic2e1 = joint.lky.ic2e1
#' @export
query.proto.ic2e1 = query.lky.ic2e1

#' @export
joint.proto.122       = function (c, m, b, a) joint.proto (joint.cgm.122 (c, m, b), a)
#' @export
query.proto.122.joint = function (j) joint.query.driver (j, q.cgm.122)
#' @export
query.proto.122       = function (c, m, b, a) { query.proto.122.joint (joint.proto.122 (c, m, b, a)) }

#' @export
joint.proto.221       = function (c, m, b, a) joint.proto (joint.cgm.221 (c, m, b), a)
#' @export
query.proto.221.joint = function (j) joint.query.driver (j, q.cgm.221)
#' @export
query.proto.221       = function (c, m, b, a) { query.proto.221.joint (joint.proto.221 (c, m, b, a)) }
