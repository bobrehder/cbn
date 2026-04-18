source ("R/plib.R")

#############################################################################
# Routines that return joint distributions for causal graphical models (cgms).
#
# Naming conventions:
#   c - Parameter representing the base rate of a cause.
#   m - Parameter representing the strength, or power, of a causal relationship.
#       Can be generative or inhibitory.
#   b - Paremeter representing the strength of some unspecified alternative causes of a variable.
#
# Most cgms specify a noisy-or integration function. In that case -1 <= m <= 1.
# But many versions specify a linear integration function, in which case m causal strength is unlimited.
#
# Most are accompanied by query routines that return answers to different questions
# about a joint:
#     c queries: conditional probability
#     m queries: marginal probability
#     j queries: joint probability (entries in the joint itself)
#############################################################################
# Properties of each cgm parameter.
min.cgm.p = 1e-10; max.cgm.p = 1 - min.cgm.p
cgm.p.range = c (low = min.cgm.p, high = max.cgm.p)

#' @export
var.p = function (v, p)
  ifelse (v == 1, p, 1 - p)

#############################################################################
# Generic routines for arbitrary network of (independent) causal relations.
#   ms  - square matrix of causal strengths (rows must be named, no cycles)
#   bs  - background causes of each variable (appear in same order as in ms)
# The causal relations can be generative (positive causal strength) or preventative (negative).
# Noisy-logical functions are assumed.
#############################################################################
#' @export
joint.cgm.generic = function (ms, bs) {
  vs = rownames (ms)
  j = joint.skeleton (vs)
  j$p = 1
  joint.cgm.generic.driver (j, 1:length (vs), ms, bs)
}

# Same as joint.cgm.generic but logistic functions are assumed.
#' @export
joint.cgm.linear.generic = function (ws, w0s) {
  vs = rownames (ws)
  j = joint.skeleton (vs)
  j$p = 1
  joint.cgm.generic.driver (j, 1:length (vs), ws, w0s, integration.fun=e.given.icn.linear)
}

# Same as joint.cgm.generic except that jr is the joint distribution of the root nodes.
#' @export
joint.cgm.generic.correlated = function (jr, ms, bs) {
  vs = rownames (ms)
  stopifnot (all (joint.vs (jr) %in% vs))
  child.vis = which (!(vs %in% names (jr)))
  # Merge the joints for the children and the root nodes (must put columns back in caller's order).
  j = merge (jr, joint.skeleton (vs[child.vis]), by = NULL)[, c (vs, 'p')]
  joint.cgm.generic.driver (j, child.vis, ms, bs)
}

#' @export
joint.cgm.linear.generic.correlated = function (jr, ws, w0s) {
  vs = rownames (ws)
  stopifnot (all (joint.vs (jr) %in% vs))
  child.vis = which (!(vs %in% names (jr)))
  # Merge the joints for the children and the root nodes (must put columns back in caller's order).
  j = merge (jr, joint.skeleton (vs[child.vis]), by=NULL)[, c (vs, 'p')]
  joint.cgm.generic.driver (j, child.vis, ws, w0s, integration.fun=e.given.icn.linear)
}

# Utility routine.
# Compute joint probabilities.
# j$p is the probability of the root nodes. child.vis are the child (non-root) nodes.
#' @export
joint.cgm.generic.driver = function (j, child.vis, ms, bs, integration.fun=e.given.icn) {
  ps.for.vi = function (vi) {
    pi = ms[,vi] != 0  # Parents of variable vi
    ms = ms[,vi][pi]  # Strength of the links from the parents
    b = bs[vi]        # Strength of variable vi's background causes.
    # Compute the probability of variable i in each network state.
    apply (j[,joint.vs (j)], 1, \(x) {
      integration.fun (x[vi], ms, b, x[pi])
    })
  }
  stopifnot (nrow (ms) == length (bs), nrow (ms) == ncol (ms), all (diag (ms) == 0))
  # Compute ps for each child variable in each network state.
  child.ps = sapply (child.vis, ps.for.vi)
  # For each network state, multiply the probability of the root nodes
  # and the probabilities of the children.
  j$p = j$p * apply (child.ps, 1, prod)
  stopifnot (equal.within.tol (sum (j$p), 1))
  joint.w.rownames (joint.sorted (j))
}

#' @export
query.cgm.generic = function (ms, bs, max.conditioners=1, cp.qs = NULL) {
  joint.query (joint.cgm.generic (ms, bs), max.conditioners, cp.qs)
}

# Returns the joint of a randomly constructed cgm.
# no.vars is the number of variables in the graph; density is the density of the causal links.
# Names of the variables in the returned joint are x1, x2, ....
#' @export
random.cgm.topology.joint =function (no.vars, density, c, m, b) {
  stopifnot (no.vars > 1)
  # Compute every possible causal link (in which all variables are causally related, albeit wo/cycles).
  # Each list element is an index into a square strength matrix.
  possible.links = combn (1:no.vars, 2, simplify=F)
  # Compute the number of links that should have non-zero entries strengths.
  no.links = round (density * length (possible.links))
  # Pick a random subset of the possible links.
  links = possible.links[sample (1:length (possible.links), no.links)]
  # Convert to an index matrix.
  links = matrix (as.numeric (unlist (links)), byrow=T, nrow=no.links, ncol=2)
  # Initialize square stength matrix to all zeros, then set subset of cells to m.
  ms = matrix (0, nrow=no.vars, ncol=no.vars)
  ms[links] = m
  # Identify root nodes, nodes with no incoming links.
  root.idx = apply (ms, 2, function (incoming.ms) all (incoming.ms == 0))
  bs = ifelse (root.idx, c, b)
  rownames (ms) = sapply (1:no.vars, function (i) paste ('x', i, sep=''))
  joint.cgm.generic (ms, bs)
}

#############################################################################
# One variable.
#############################################################################
#' @export
joint.one.var = function (p) {
  j = data.frame (x = c (0, 1), p = c (1 - p, p))
  joint.w.rownames (j)
}

#############################################################################
# One cause, one effect.
#############################################################################
j.cgm.c1e1 = joint.skeleton (c ("c", "e"))

#' @export
joint.cgm.c1e1.generic = function (c, m, b, integrate.fun) {
  j = j.cgm.c1e1
  j$p = integrate.fun (j$e, m, b, j$c) * var.p (j$c, c)
  j
}

#' @export
joint.cgm.c1e1        = function (c, m, b)  joint.cgm.c1e1.generic (c, m, b,  e.given.icn)
#' @export
joint.cgm.c1e1.linear = function (c, w, w0) joint.cgm.c1e1.generic (c, w, w0, e.given.icn.linear)

#' @export
q.cgm.c1e1 = joint.query.skeleton (j.cgm.c1e1)
#' @export
query.cgm.c1e1.joint = function (j) joint.query.driver (j, q.cgm.c1e1)
#' @export
query.cgm.c1e1       = function (c, m, b) query.cgm.c1e1.joint (joint.cgm.c1e1 (c, m, b))

#############################################################################
# GRAPHS WITH THREE VARIABLES.
#############################################################################

#############################################################################
# One cause with two effects.
#############################################################################
j.cgm.c1e2 = joint.skeleton (c ("c", "ea", "eb"))

#' @export
joint.cgm.c1e2.generic = function (c, ma, mb, ba, bb, integrate.fun) {
  j = j.cgm.c1e2
  j$p = integrate.fun (j$ea, ma, ba, j$c) * integrate.fun (j$eb, mb, bb, j$c) * var.p (j$c, c)
  j
}

#' @export
joint.cgm.c1e2             = function (c, m, b)             joint.cgm.c1e2.generic (c, m,  m,  b,   b,   e.given.icn)
#' @export
joint.cgm.c1e2.linear      = function (c, w, w0)            joint.cgm.c1e2.generic (c, w,  w,  w0,  w0,  e.given.icn.linear)
#' @export
joint.cgm.c1e2.full        = function (c, ma, mb, ba,  bb)  joint.cgm.c1e2.generic (c, ma, mb, ba,  bb,  e.given.icn)
#' @export
joint.cgm.c1e2.linear.full = function (c, wa, wb, w0a, w0b) joint.cgm.c1e2.generic (c, wa, wb, w0a, w0b, e.given.icn.linear)

q.cgm.c1e2 = joint.query.skeleton (j.cgm.c1e2, max.conditioners=2)

#' @export
query.cgm.c1e2.joint = function (j) joint.query.driver (j, q.cgm.c1e2)
#' @export
query.cgm.c1e2       = function (c, m, b)           query.cgm.c1e2.joint (joint.cgm.c1e2      (c, m, b))
#' @export
query.cgm.c1e2.full  = function (c, ma, mb, ba, bb) query.cgm.c1e2.joint (joint.cgm.c1e2.full (c, ma, mb, ba, bb))

#############################################################################
# Generic structures and functions for networks involving two causes (ca and cb) and one effect.
# Used by ic2e1 and cc2e1 network routines.
#############################################################################
j.cgm.c2e1 = joint.skeleton (c("ca", "cb", "e"))
q.cgm.c2e1 = joint.query.skeleton (j.cgm.c2e1, max.conditioners=2)
#' @export
query.cgm.c2e1.joint = function (j) joint.query.driver (j, q.cgm.c2e1)

#############################################################################
# An effect (e) with two independent causes (ca and cb). Both noisy-or and linear integration functions are defined.
#############################################################################
#' @export
joint.cgm.ic2e1.generic = function (ca, cb, ma, mb, b, integrate.fun) {
  j = j.cgm.c2e1
  j$p = apply (j, 1, \(s1) integrate.fun (s1['e'], c (ma, mb), b, s1[c ('ca','cb')])) *
    var.p (j$ca, ca) * var.p (j$cb, cb)
  #if (any (j$p == 0))
  #  browser ()
  j
}

#' @export
joint.cgm.ic2e1              = function (c, m, b)            joint.cgm.ic2e1.generic (c,  c,  m,  m,  b,  e.given.icn)
#' @export
joint.cgm.ic2e1.linear       = function (c, w, w0)           joint.cgm.ic2e1.generic (c,  c,  w,  w,  w0, e.given.icn.linear)
#' @export
joint.cgm.ic2e1.full         = function (ca, cb, ma, mb, b)  joint.cgm.ic2e1.generic (ca, cb, ma, mb, b,  e.given.icn)
#' @export
joint.cgm.ic2e1.linear.full  = function (ca, cb, wa, wb, w0) joint.cgm.ic2e1.generic (ca, cb, wa, wb, w0, e.given.icn.linear)

#' @export
query.cgm.ic2e1             = function (c, m, b)            { query.cgm.c2e1.joint (joint.cgm.ic2e1             (c, m, b)) }
#' @export
query.cgm.ic2e1.full        = function (ca, cb, ma, mb, b)  { query.cgm.c2e1.joint (joint.cgm.ic2e1.full        (ca, cb, ma, mb, b)) }
#' @export
query.cgm.ic2e1.linear      = function (c, w, w0)           { query.cgm.c2e1.joint (joint.cgm.ic2e1.linear      (c, w, w0)) }
#' @export
query.cgm.ic2e1.linear.full = function (ca, cb, wa, wb, w0) { query.cgm.c2e1.joint (joint.cgm.ic2e1.linear.full (ca, cb, wa, wb, w0)) }

#############################################################################
# An effect (e) with two conjunctive causes (ca and cb). Both noisy-or and
# linear intergration functions are defined.
#############################################################################
#' @export
joint.cgm.cc2e1.generic = function (ca, cb, m, b, integrate.fun) {
  j = j.cgm.c2e1
  j$p = apply (j, 1, function (s1) integrate.fun (s1['e'], m, b, s1[c ('ca','cb')])) *
    var.p (j$ca, ca) * var.p (j$cb, cb)
  j
}

#' @export
joint.cgm.cc2e1             = function (c, m, b)       joint.cgm.cc2e1.generic (c,  c,  m, b,  e.given.ccn)
#' @export
joint.cgm.cc2e1.linear      = function (c, w, w0)      joint.cgm.cc2e1.generic (c,  c,  w, w0, e.given.ccn.linear)
#' @export
joint.cgm.cc2e1.full        = function (ca, cb, m, b)  joint.cgm.cc2e1.generic (ca, cb, m, b,  e.given.ccn)
#' @export
joint.cgm.cc2e1.linear.full = function (ca, cb, w, w0) joint.cgm.cc2e1.generic (ca, cb, w, w0, e.given.ccn.linear)

#' @export
query.cgm.cc2e1             = function (c, m, b)       query.cgm.c2e1.joint (joint.cgm.cc2e1             (c, m, b))
#' @export
query.cgm.cc2e1.linear      = function (c, w, w0)      query.cgm.c2e1.joint (joint.cgm.cc2e1.linear      (c, w, w0))
#' @export
query.cgm.cc2e1.full        = function (ca, cb, m, b)  query.cgm.c2e1.joint (joint.cgm.cc2e1.full        (ca, cb, m, b))
#' @export
query.cgm.cc2e1.linear.full = function (ca, cb, w, w0) query.cgm.c2e1.joint (joint.cgm.cc2e1.linear.full (ca, cb, w, w0))

#############################################################################
# An effect (e) with two complex causes (ca and cb) that have both an independent and conjunctive effect.
#############################################################################
#' @export
joint.cgm.xc2e1.generic = function (c, m, mcc, b, integrate.fun) {
  j = j.cgm.c2e1
  j$p = apply (j, 1, function (s1) {
    integrate.fun (s1['e'], c (m, m), mcc, b, s1[c ('ca','cb')])
  }) * var.p (j$ca, c) * var.p (j$cb, c)
  j
}

#' @export
joint.cgm.xc2e1.generic.full = function (ca, cb, ma, mb, mcc, b, integrate.fun) {
  j = j.cgm.c2e1
  j$p = apply (j, 1, function (s1) integrate.fun (s1['e'], c (ma, mb), mcc, b, s1[c ('ca','cb')])) *
      var.p (j$ca, ca) * var.p (j$cb, cb)
  j
}

#' @export
joint.cgm.xc2e1             = function (c, mi, mcc, b)          joint.cgm.xc2e1.generic      (c, mi, mcc, b, e.given.xcn)
#' @export
joint.cgm.xc2e1.linear      = function (c, w, wcc, w0)          joint.cgm.xc2e1.generic      (c,  w,  wcc, w0, e.given.xcn.linear)
#' @export
joint.cgm.xc2e1.full        = function (ca, cb, ma, mb, mcc, b) joint.cgm.xc2e1.generic.full (ca, cb, ma, mb, mcc, b, e.given.xcn)
#' @export
joint.cgm.xc2e1.linear.full = function (ca, cb, ma, mb, mcc, b) joint.cgm.xc2e1.generic.full (ca, cb, ma, mb, mcc, b, e.given.xcn.linear)

#' @export
query.cgm.xc2e1             = function (c, mi, mcc, b)            query.cgm.c2e1.joint (joint.cgm.xc2e1      (c, mi, mcc, b))
#' @export
query.cgm.xc2e1.full        = function (ca, cb, ma, mb, mcc, b)   query.cgm.c2e1.joint (joint.cgm.xc2e1.full (ca, cb, ma, mb, mcc, b))
#' @export
query.cgm.xc2e1.linear      = function (c, w, wcc, w0)            query.cgm.c2e1.joint (joint.cgm.xc2e1.linear (c, w, wcc, w0))
#' @export
query.cgm.xc2e1.linear.full = function (ca, cb, wa, wb, wcc, w0)  query.cgm.c2e1.joint (joint.cgm.xc2e1.linear.full (ca, cb, wa, wb, wcc, w0))

#############################################################################
# Three element chain: root (r) -> intermediate (i) -> terminal (t).
#############################################################################
j.cgm.ch3 = joint.skeleton (c ("r","i","t"))

#' @export
joint.cgm.ch3.generic = function (c, m.ri, b.i, m.it, b.t, integrate.fun) {
  j = j.cgm.ch3
  j$p = integrate.fun (j$t, m.it, b.t, j$i) * integrate.fun (j$i, m.ri, b.i, j$r) * var.p (j$r, c)
  j
}

#' @export
joint.cgm.ch3              = function (c, m, b)                   joint.cgm.ch3.generic (c, m,    b,    m,    b,    e.given.icn)
#' @export
joint.cgm.ch3.linear       = function (c, w, w0)                  joint.cgm.ch3.generic (c, w,    w0,   w,    w0,   e.given.icn.linear)
#' @export
joint.cgm.ch3.full         = function (c, m.ri, b.i, m.it, b.t)   joint.cgm.ch3.generic (c, m.ri, b.i,  m.it, b.t,  e.given.icn)
#' @export
joint.cgm.ch3.linear.full  = function (c, w.ri, w0.i, w.it, w0.t) joint.cgm.ch3.generic (c, w.ri, w0.i, w.it, w0.t, e.given.icn.linear)

q.cgm.ch3 = joint.query.skeleton (j.cgm.ch3, max.conditioners=2)
#' @export
query.cgm.ch3.joint = function (j) joint.query.driver (j, q.cgm.ch3)
#' @export
query.cgm.ch3             = function (c, m, b)                   { query.cgm.ch3.joint (joint.cgm.ch3             (c, m, b)) }
#' @export
query.cgm.ch3.full        = function (c, m.ri, b.i, m.it, b.t)   { query.cgm.ch3.joint (joint.cgm.ch3.full        (c, m.ri, b.i, m.it, b.t)) }
#' @export
query.cgm.ch3.linear      = function (c, w, w0)                  { query.cgm.ch3.joint (joint.cgm.ch3.linear      (c, w, w0)) }
#' @export
query.cgm.ch3.linear.full = function (c, w.ri, w0.i, w.it, w0.t) { query.cgm.ch3.joint (joint.cgm.ch3.linear.full (c, w.ri, w0.i, w.it, w0.t)) }

#############################################################################
# A three-element chain in which the root and terminal effect are directly related
#############################################################################
#' @export
joint.cgm.direct.ch.full = function (c, m.r.i, b.i, m.r.t, m.i.t, b.t) {
  j = j.cgm.ch3
  j$p = e.given.icn (j$t, c (m.r.t, m.i.t), b.t, j[,c('r','i')]) * e.given.icn (j$i, m.r.i, b.i, j$r) * var.p (j$r, c)
  j
}

#' @export
joint.cgm.direct.ch = function (c, m, b) joint.cgm.direct.ch.full (c, m, b, m, m, b)

#############################################################################
# GRAPHS WITH FOUR VARIABLES.
#############################################################################

#############################################################################
# One cause with three effects.
#############################################################################
j.cgm.c1e3 = joint.skeleton (c("c", "ea", "eb", "ec"))

#' @export
joint.cgm.c1e3.generic = function (c, ma, mb, mc, ba, bb, bc, integrate.fun) {
  j = j.cgm.c1e3
  j$p = integrate.fun (j$ea, ma, ba, j$c) * integrate.fun (j$eb, mb, bb, j$c) * integrate.fun (j$ec, mc, bc, j$c) * var.p (j$c, c)
  j
}

#' @export
joint.cgm.c1e3             = function (c, m, b)                      joint.cgm.c1e3.generic (c, m,  m,  m,  b,   b,   b,   e.given.icn)
#' @export
joint.cgm.c1e3.linear      = function (c, w, w0)                     joint.cgm.c1e3.generic (c, w,  w,  w,  w0,  w0,  w0,  e.given.icn.linear)
#' @export
joint.cgm.c1e3.full        = function (c, ma, mb, mc, ba, bb, bc)    joint.cgm.c1e3.generic (c, ma, mb, mc, ba,  bb,  bc,  e.given.icn)
#' @export
joint.cgm.c1e3.linear.full = function (c, ma, mb, mc, w0a, w0b, w0c) joint.cgm.c1e3.generic (c, ma, mb, mc, w0a, w0b, w0c, e.given.icn.linear)

q.cgm.c1e3 = joint.query.skeleton (j.cgm.c1e3, max.conditioners=2)
#' @export
query.cgm.c1e3.joint = function (j) joint.query.driver (j, q.cgm.c1e3)
#' @export
query.cgm.c1e3       = function (c, m, b)                   query.cgm.c1e3.joint (joint.cgm.c1e3 (c, m, b))
#' @export
query.cgm.c1e3.full  = function (c, ma, mb, mc, ba, bb, bc) query.cgm.c1e3.joint (joint.cgm.c1e3.full (c, ma, mb, mc, ba, bb, bc))

#############################################################################
# An effect (e) with three independent causes (ca, cb, and cc).
#############################################################################
j.cgm.ic3e1 = joint.skeleton (c("ca", "cb", "cc", "e"))

#' @export
joint.cgm.ic3e1.generic = function (ca, cb, cc, ma, mb, mc, b, integrate.fun) {
  j = j.cgm.ic3e1
  j$p = apply (j, 1, function (s1) integrate.fun (s1['e'], c (ma, mb, mc), b, s1[c ('ca','cb','cc')])) *
    var.p (j$ca, ca) * var.p (j$cb, cb) * var.p (j$cc, cc)
  j
}

#' @export
joint.cgm.ic3e1              = function (c, m, b)                    joint.cgm.ic3e1.generic (c,  c,  c,  m,  m,  m,  b,  e.given.icn)
#' @export
joint.cgm.ic3e1.linear       = function (c, w, w0)                   joint.cgm.ic3e1.generic (c,  c,  c,  w,  w,  w,  w0, e.given.icn.linear)
#' @export
joint.cgm.ic3e1.full         = function (ca, cb, cc, ma, mb, mc, b)  joint.cgm.ic3e1.generic (ca, cb, cc, ma, mb, mc, b,  e.given.icn)
#' @export
joint.cgm.ic3e1.linear.full  = function (ca, cb, cc, wa, wb, wc, w0) joint.cgm.ic3e1.generic (ca, cb, cc, wa, wb, wc, w0, e.given.icn.linear)

q.cgm.ic3e1 = joint.query.skeleton (j.cgm.ic3e1, max.conditioners=2)
#' @export
query.cgm.ic3e1.joint = function (j) joint.query.driver (j, q.cgm.ic3e1)
#' @export
query.cgm.ic3e1       = function (c, m, b)                   query.cgm.ic3e1.joint (joint.cgm.ic3e1 (c, m, b))
#' @export
query.cgm.ic3e1.full  = function (ca, cb, cc, ma, mb, mc, b) query.cgm.ic3e1.joint (joint.cgm.ic3e1.full (ca, cb, cc, ma, mb, mc, b))

#############################################################################
# An effect (e) with two independent causes with a shared "enabler."
#############################################################################
j.cgm.ic2en1 = joint.skeleton (c("ca", "cb", "en", "e"))

#' @export
joint.cgm.ic2en1.full = function (ca, cb, en, ma, mb, b) {
  j = j.cgm.ic2en1
  j$p = e.given.ic2en1 (j$e, ma, mb, b, j$ca, j$cb, j$en) * var.p (j$ca, ca) * var.p (j$cb, cb) * var.p (j$en, en)
  j
}

#' @export
joint.ic2en1 = function (c, en, m, b) joint.cgm.ic2en1.full (c, c, en, m, m, b)

#############################################################################
# An unbalanced collider
#############################################################################
j.cgm.unbalanced.collider = joint.skeleton (c("a", "b", "c", "d"))

#' @export
joint.cgm.unbalanced.collider = function (c, m, b) {
  j = j.cgm.unbalanced.collider
  j$p =
    apply (j, 1, \(s1) e.given.icn (s1['d'], c (m, m), b, s1[c ('b','c')])) *
    e.given.icn (j$b, m, b, j$a) * var.p (j$a, c) * var.p (j$c, c)
  j
}

#############################################################################
# Four element chain: W -> X -> Y -> Z.
#############################################################################
j.cgm.ch4 = joint.skeleton (c ("w", "x", "y", "z"))

#' @export
joint.cgm.ch4.generic = function (c, m.wx, b.x, m.xy, b.y, m.yz, b.z, integrate.fun) {
  j = j.cgm.ch4
  j$p = integrate.fun (j$z, m.yz, b.z, j$y) * integrate.fun (j$y, m.xy, b.y, j$x) *
    integrate.fun (j$x, m.wx, b.x, j$w) * var.p (j$w, c)
  j
}

#' @export
joint.cgm.ch4 = function (c, m, b) joint.cgm.ch4.generic (c, m, b, m, b, m, b, e.given.icn)

q.cgm.ch4 = joint.query.skeleton (j.cgm.ch4, max.conditioners=2)
#' @export
query.cgm.ch4.joint = function (j) joint.query.driver (j, q.cgm.ch4)
#' @export
query.cgm.ch4       = function (c, m, b) query.cgm.ch4.joint (joint.cgm.ch4 (c, m, b))

#############################################################################
# Three element chain (A -> B -> C) with an isolated feature (D).
#############################################################################
j.cgm.ch3i1 = joint.skeleton (c ("a", "b", "c", "d"))

#' @export
joint.cgm.ch3i1 = function (c.a, m.ab, m.bc, b.b, b.c, b.d) {
  j = j.cgm.ch3i1
  j$p = e.given.icn (j$c, m.bc, b.c, j$b) * e.given.icn (j$b, m.ab, b.b, j$a) * var.p (j$a, c.a) * var.p (j$d, b.d)
  j
}

q.cgm.ch3i1 = joint.query.skeleton (j.cgm.ch3i1, max.conditioners=0)
#' @export
query.cgm.ch3i1.joint = function (j) joint.query.driver (j, q.cgm.ch3i1)
#' @export
query.cgm.ch3i1       = function (c.a, m.ab, m.bc, b.b, b.c, b.d) query.cgm.ch3i1.joint (joint.cgm.ch3i1 (c.a, m.ab, m.bc, b.b, b.c, b.d))

#############################################################################
# A diamond: A root cause (r), with two intermediate effects (i), which have a common effect (e)
#############################################################################
j.cgm.diamond = joint.skeleton (c ("w", "x", "y", "z"))

#' @export
joint.cgm.diamond.full.generic = function (c, m.wx, b.x, m.wy, b.y, m.xz, m.yz, b.z, integrate.fun) {
  j = j.cgm.diamond
  j$p = integrate.fun (j$z, c (m.xz, m.yz), b.z, j[,c ('x','y')]) * integrate.fun (j$x, m.wx, b.x, j$w) *
    integrate.fun (j$y, m.wy, b.y, j$w) * var.p (j$w, c)
  j
}

#' @export
joint.cgm.diamond = function (c, m, b)
  joint.cgm.diamond.full (c, m, b, m, b, m, m, b)
#' @export
joint.cgm.diamond.full = function (c, m.wx, b.x, m.wy, b.y, m.xz, m.yz, b.z)
  joint.cgm.diamond.full.generic (c, m.wx, b.x, m.wy, b.y, m.xz, m.yz, b.z, e.given.icn)
#' @export
joint.cgm.diamond.linear = function (c, w, w0)
  joint.cgm.diamond.linear.full (c, w, w0, w, w0, w, w, w0)
#' @export
joint.cgm.diamond.linear.full = function (c, w.wx, w0.x, w.wy, w0.y, w.xz, w.yz, w0.z)
  joint.cgm.diamond.full.generic (c, w.wx, w0.x, w.wy, w0.y, w.xz, w.yz, w0.z, e.given.icn.linear)

q.cgm.diamond = joint.query.skeleton (j.cgm.diamond, max.conditioners=2)
#' @export
query.cgm.diamond.joint  = function (j) joint.query.driver (j, q.cgm.diamond)
#' @export
query.cgm.diamond        = function (c, m, b) query.cgm.diamond.joint (joint.cgm.diamond (c, m, b))
#' @export
query.cgm.diamond.linear = function (c, m, b) query.cgm.diamond.joint (joint.cgm.diamond.linear (c, m, b))

#############################################################################
# A common cause with an extra cause (ac) of one of the effects (e1).
#############################################################################
j.cgm.cc2.ac = joint.skeleton (c ("c", "a", "ea", "eb"))

#' @export
joint.cgm.cc2.ac = function (c, m, b, c.a, m.a) {
  j = j.cgm.cc2.ac
  j$p = e.given.icn (j$ea, c (m, m.a), b, j[,c ('c','a')]) * e.given.icn (j$eb, m, b, j$c) * var.p (j$c, c) * var.p (j$a, c.a)
  j
}

#############################################################################
# GRAPHS WITH FIVE VARIABLES.
#############################################################################

#############################################################################
# A diamond with an extra cause
#############################################################################
j.cgm.extended.diamond = joint.skeleton (c ("A","B","C","D","E"))

#' @export
joint.cgm.extended.diamond = function (c, m, b, integrate.fun=e.given.icn) {
  j = j.cgm.extended.diamond
  j$p =
    integrate.fun (j$E, c (m, m), b, j[,c ('C','D')]) *
    integrate.fun (j$C, m, b, j$B) *
    integrate.fun (j$D, m, b, j$B) *
    integrate.fun (j$B, m, b, j$A) *
    var.p (j$A, c)
  j
}

q.cgm.extended.diamond = joint.query.skeleton (j.cgm.extended.diamond, max.conditioners=2)

#############################################################################
# One cause with four effects.
#############################################################################
j.cgm.c1e4 = joint.skeleton (c ("c", "ea", "eb", "ec", "ed"))

#' @export
joint.cgm.c1e4.generic = function (c, ma, mb, mc, md, ba, bb, bc, bd, integrate.fun) {
  j = j.cgm.c1e4
  j$p = integrate.fun (j$ea, ma, ba, j$c) * integrate.fun (j$eb, mb, bb, j$c) *
    integrate.fun (j$ec, mc, bc, j$c) * integrate.fun (j$ed, md, bd, j$c) * var.p (j$c, c)
  j
}

#' @export
joint.cgm.c1e4  = function (c, m, b)
  joint.cgm.c1e4.generic (c, m, m, m, m, b, b, b, b, e.given.icn)
#' @export
joint.cgm.c1e4.linear = function (c, w, w0)
  joint.cgm.c1e4.generic (c, w, w, w, w, w0, w0, w0, w0, e.given.icn.linear)
#' @export
joint.cgm.c1e4.full = function (c, ma, mb, mc, md,ba, bb, bc, bd)
  joint.cgm.c1e4.generic (c, ma, mb, mc, md, ba, bb, bc, bd, e.given.icn)
#' @export
joint.cgm.c1e4.linear.full = function (c, wa, wb, wc, wd, w0a, w0b, w0c, w0d)
  joint.cgm.c1e4.generic (c, wa, wb, wc, wd, w0a, w0b, w0c, w0d, e.given.icn.linear)

q.cgm.c1e4 = joint.query.skeleton (j.cgm.c1e4, max.conditioners=2)
#' @export
query.cgm.c1e4.joint = function (j)
  joint.query.driver (j, q.cgm.c1e4)
#' @export
query.cgm.c1e4 = function (c, m, b)
  query.cgm.c1e4.joint (joint.cgm.c1e4 (c, m, b))
#' @export
query.cgm.c1e4.full  = function (c, ma, mb, mc, md, ba, bb, bc, bd)
  query.cgm.c1e4.joint (joint.cgm.c1e4.full (c, ma, mb, mc, md, ba, bb, bc, bd))

#############################################################################
# An effect (e) with four independent causes (ca, cb, cc, and cd).
#############################################################################
j.cgm.ic4e1 = joint.skeleton (c("ca", "cb", "cc", "cd", "e"))

#' @export
joint.cgm.ic4e1.generic = function (ca, cb, cc, cd, ma, mb, mc, md, b, integrate.fun) {
  j = j.cgm.ic4e1
  j$p = apply (j, 1, \(s1) {
    integrate.fun (s1['e'], c (ma, mb, mc, md), b, s1[c ('ca','cb','cc','cd')])
  })
  j$p =  j$p * var.p  (j$ca, ca) * var.p (j$cb, cb) * var.p (j$cc, cc) * var.p (j$cd, cd)
  j
}

#' @export
joint.cgm.ic4e1 = function (c, m, b)
  joint.cgm.ic4e1.generic (c, c, c, c, m, m, m, m, b, e.given.icn)
#' @export
joint.cgm.ic4e1.linear = function (c, w, w0)
  joint.cgm.ic4e1.generic (c, c, c, c, w, w, w, w, w0, e.given.icn.linear)
#' @export
joint.cgm.ic4e1.full = function (ca, cb, cc, cd, ma, mb, mc, md, b)
  joint.cgm.ic4e1.generic (ca, cb, cc, cd, ma, mb, mc, md, b,  e.given.icn)
#' @export
joint.cgm.ic4e1.linear.full  = function (ca, cb, cc, cd, wa, wb, wc, wd, w0)
  joint.cgm.ic4e1.generic (ca, cb, cc, cd, wa, wb, wc, wd, w0, e.given.icn.linear)

q.cgm.ic4e1 = joint.query.skeleton (j.cgm.ic4e1, max.conditioners=2)
#' @export
query.cgm.ic4e1.joint = function (j)
  joint.query.driver (j, q.cgm.ic4e1)
#' @export
query.cgm.ic4e1       = function (c, m, b)
  query.cgm.ic4e1.joint (joint.cgm.ic4e1 (c, m, b))
#' @export
query.cgm.ic4e1.full  = function (ca, cb, cc, cd, ma, mb, mc, md, b)
  query.cgm.ic4e1.joint (joint.cgm.ic4e1.full (ca, cb, cc, cd, ma, mb, mc, md, b))

#############################################################################
# A 2-1-2 network
#############################################################################
j.cgm.212 = joint.skeleton (c("xa", "xb", "y", "za", "zb"))

#' @export
joint.cgm.212 = function (c, m, b) {
  j = j.cgm.212
  j$p = e.given.icn (j$za, m, b, j$y) * e.given.icn (j$zb, m, b, j$y) * e.given.icn (j$y, c (m, m), b, j[,c ('xa','xb')]) *
    var.p (j$xa, c) * var.p (j$xb, c)
  j
}

q.cgm.212 = joint.query.skeleton (j.cgm.212, max.conditioners=1)
#' @export
query.cgm.212.joint = function (j) joint.query.driver (j, q.cgm.212)
#' @export
query.cgm.212       = function (c, m, b) query.cgm.212.joint (joint.cgm.212 (c, m, b))

#############################################################################
# A 3-1-1 network
#############################################################################
j.cgm.311 = joint.skeleton (c("xa", "xb", "xc", "y", "z"))

#' @export
joint.cgm.311 = function (c, m, b) {
  j = j.cgm.311
  j$p =
    e.given.icn (j$z, m, b, j$y) * e.given.icn (j$y, c (m, m, m), b, j[,c('xa','xb','xc')]) *
    var.p (j$xa, c) * var.p (j$xb, c) * var.p (j$xc, c)
  j
}

q.cgm.311 = joint.query.skeleton (j.cgm.311, max.conditioners=1)
#' @export
query.cgm.311.joint = function (j) joint.query.driver (j, q.cgm.311)
#' @export
query.cgm.311       = function (c, m, b) query.cgm.311.joint (joint.cgm.311 (c, m, b))

#############################################################################
# A 1-1-3 network
#############################################################################
j.cgm.113 = joint.skeleton (c("x", "y", "za", "zb", "zc"))

#' @export
joint.cgm.113 = function (c, m, b) {
  j = j.cgm.113
  j$p = e.given.icn (j$za, m, b, j$y) * e.given.icn (j$zb, m, b, j$y) * e.given.icn (j$zc, m, b, j$y) * e.given.icn (j$y, m, b, j$x) * var.p (j$x, c)
  j
}

q.cgm.113 = joint.query.skeleton (j.cgm.113, max.conditioners=1)
#' @export
query.cgm.113.joint = function (j) joint.query.driver (j, q.cgm.113)
#' @export
query.cgm.113       = function (c, m, b) query.cgm.113.joint (joint.cgm.113 (c, m, b))

#############################################################################
# A 1-2-2 network
#############################################################################
j.cgm.122 = joint.skeleton (c("x", "ya", "yb", "za", "zb"))

#' @export
joint.cgm.122.full = function (c, m.x.ya, m.x.yb, m.ya.za, m.yb.zb, b.ya, b.yb, b.za, b.zb) {
  j = j.cgm.122
  j$p = e.given.icn (j$za, m.ya.za, b.za, j$ya) * e.given.icn (j$ya, m.x.ya, b.ya, j$x) *
    e.given.icn (j$zb, m.yb.zb, b.zb, j$yb) * e.given.icn (j$yb, m.x.yb, b.yb, j$x) * var.p (j$x, c)
  j
}

#' @export
joint.cgm.122 = function (c, m, b) joint.cgm.122.full (c, m, m, m, m, b, b, b, b)

q.cgm.122 = joint.query.skeleton (j.cgm.122, max.conditioners=1)
#' @export
query.cgm.122.joint = function (j) joint.query.driver (j, q.cgm.122)
#' @export
query.cgm.122       = function (c, m, b) query.cgm.122.joint (joint.cgm.122 (c, m, b))

#' @export
query.cgm.122.full = function (c, m.x.ya, m.x.yb, m.ya.za, m.yb.zb, b.ya, b.yb, b.za, b.zb)
  query.cgm.122.joint (joint.cgm.122.full (c, m.x.ya, m.x.yb, m.ya.za, m.yb.zb, b.ya, b.yb, b.za, b.zb))

#############################################################################
# A 2-2-1 network
#############################################################################
j.cgm.221 = joint.skeleton (c("za", "zb", "ya", "yb", "x"))

#' @export
joint.cgm.221.full = function (c.za, c.zb, m.za.ya, m.zb.yb, m.ya.x, m.yb.x, b.ya, b.yb, b.x) {
  j = j.cgm.221
  j$p =
    e.given.icn (j$x, c (m.ya.x, m.yb.x), b.x, j[,c ('ya','yb')]) *
    e.given.icn (j$ya, m.za.ya, b.ya, j$za) * e.given.icn (j$yb, m.zb.yb, b.yb, j$zb) *
    var.p (j$za, c.za) * var.p (j$zb, c.zb)
  j
}

#' @export
joint.cgm.221    = function (c, m, b)     joint.cgm.221.full (c, c, m, m, m, m, b, b, b)
#' @export
joint.cgm.221.bx = function (c, m, b, bx) joint.cgm.221.full (c, c, m, m, m, m, b, b, bx)

# Same as joint.cgm.221 but allows X to have its own b parameter.
#' @export
joint.cgm.221.bx = function (c, m, b, bx) {
  j.cgm.221$p = joint.cgm.221.ps (j.cgm.221, c, m, b, bx)
  j.cgm.221
}

q.cgm.221 = joint.query.skeleton (j.cgm.221, max.conditioners=1)
#' @export
query.cgm.221.joint = function (j) joint.query.driver (j, q.cgm.221)
#' @export
query.cgm.221       = function (c, m, b)     { query.cgm.221.joint (joint.cgm.221    (c, m, b)) }
#' @export
query.cgm.221.bx    = function (c, m, b, bx) { query.cgm.221.joint (joint.cgm.221.bx (c, m, b, bx)) }

#' @export
query.cgm.221.full = function (c.za, c.zb, m.za.ya, m.zb.yb, m.ya.x, m.yb.x, b.ya, b.yb, b.x)
  query.cgm.221.joint (joint.cgm.221.full (c.za, c.zb, m.za.ya, m.zb.yb, m.ya.x, m.yb.x, b.ya, b.yb, b.x))

#############################################################################
# Koller & Friedman's (2009) student network
#############################################################################
j.cgm.student = joint.skeleton (c("d", "i", "g", "s", "l"))

#' @export
joint.cgm.student = function (c, m, b) {
  j = j.cgm.student
  j$p =
    e.given.icn (j$l, m, b, j$g) * e.given.icn (j$g, c (m, m), b, j[,c ('d','i')]) * e.given.icn (j$s, m, b, j$i) *
    var.p (j$d, c) * var.p (j$i, c)
  j
}

q.cgm.student = joint.query.skeleton (j.cgm.student, max.conditioners=1)
#' @export
query.cgm.student.joint = function (j) joint.query.driver (j, q.cgm.student)
#' @export
query.cgm.student       = function (c, m, b) query.cgm.student.joint (joint.cgm.student (c, m, b))

# Student network mutilated so that i=1 and g=1.
#' @export
joint.cgm.student.mutilated = function (c, m, b) {
  j = j.cgm.student
  j$p = e.given.icn (j$l, m, b, j$g) * var.p (j$g, 1) * e.given.icn (j$s, m, b, j$i) * var.p (j$d, c) * var.p (j$i, 1)
  j
}

#############################################################################
# Ic2 and cc2 networks that share a cause.
#############################################################################
j.cgm.ic2.cc2.shared.cause = joint.skeleton (c("ic", "sc", "cc", "ie", "ce"))

#' @export
joint.cgm.ic2.cc2.shared.cause = function (c, mi, mc, b) {
  j = j.cgm.ic2.cc2.shared.cause
  j$p =
    e.given.icn (j$ie, c (mi, mi), b, j[,c ('ic','sc')]) * e.given.ccn (j$ce, mc, b, j[,c ('cc','sc')]) *
    var.p (j$ic, c) * var.p (j$sc, c) * var.p (j$cc, c)
  j
}

#############################################################################
# Five element chain: V -> W -> X -> Y -> Z.
#############################################################################
j.cgm.ch5 = joint.skeleton (c ("v", "w", "x", "y", "z"))

#' @export
joint.cgm.ch5.generic = function (c, m.vw, b.w, m.wx, b.x, m.xy, b.y, m.yz, b.z, integrate.fun) {
  j = j.cgm.ch5
  j$p = integrate.fun (j$z, m.yz, b.z, j$y) * integrate.fun (j$y, m.xy, b.y, j$x) *
    integrate.fun (j$x, m.wx, b.x, j$w) * integrate.fun (j$w, m.vw, b.w, j$v) * var.p (j$v, c)
  j
}

#' @export
joint.cgm.ch5  = function (c, m, b)
  joint.cgm.ch5.generic (c, m, b, m, b, m, b, m, b, e.given.icn)
#' @export
joint.cgm.ch5.linear = function (c, w, w0)
  joint.cgm.ch5.generic (c, w, w0, w, w0, w, w0, w, w0, e.given.icn.linear)
#' @export
joint.cgm.ch5.full = function (c, ma, ba, mb, bb, mc, bc, md, bd)
  joint.cgm.ch5.generic (c, ma, ba, mb, bb, mc, bc, md, bd, e.given.icn)
#' @export
joint.cgm.ch5.linear.full = function (c, wa, w0a, wb, w0b, wc, w0c, wd, w0d)
  joint.cgm.ch5.generic (c, wa, w0a, wb, w0b, wc, w0c, wd, w0d, e.given.icn.linear)

q.cgm.ch5 = joint.query.skeleton (j.cgm.ch5, max.conditioners=2)
#' @export
query.cgm.ch5.joint = function (j)
  joint.query.driver (j, q.cgm.ch5)
#' @export
query.cgm.ch5 = function (c, m, b)
  query.cgm.ch5.joint (joint.cgm.ch5 (c, m, b))
#' @export
query.cgm.ch5.full  = function (c, ma, ba, mb, bb, mc, bc, md, bd)
  query.cgm.ch5.joint (joint.cgm.ch5.full (c, ma, ba, mb, bb, mc, bc, md, bd))

#############################################################################
# A three element chain with two irrelevant variables: X -> Y -> Z, IA, IB
#############################################################################
j.cgm.ch3.i2 = joint.skeleton (c ("x", "y", "z", "ia", "ib"))

#' @export
joint.cgm.ch3.i2 = function (c, m, b) {
  j = j.cgm.ch3.i2
  j$p = e.given.icn (j$z, m, b, j$y) * e.given.icn (j$y, m, b, j$x) *
    var.p (j$x, c) * var.p (j$ia, c) * var.p (j$ib, c)
  j
}

q.cgm.ch3.i2 = joint.query.skeleton (j.cgm.ch3.i2, max.conditioners=1)
#' @export
query.cgm.ch3.i2.joint = function (j) joint.query.driver (j, q.cgm.ch3.i2)
#' @export
query.cgm.ch3.i2       = function (c, m, b) query.cgm.ch3.i2.joint (joint.cgm.ch5 (c, m, b))

#############################################################################
# Two common cause structures that share an effect (eb)
#############################################################################
j.cgm.c2e3 = joint.skeleton (c ("ca", "cb", "ea", "eb", "ec"))

#' @export
joint.cgm.c2e3.full = function (ca, cb, maa, ba, mab, mbb, bb, mbc, bc) {
  j = j.cgm.c2e3
  j$p =
    e.given.icn (j$ea, maa, ba, j$ca) * e.given.icn (j$eb, c (mab, mbb), bb, j[,c ('ca', 'cb')]) * e.given.icn (j$ec, mbc, bc, j$cb) *
    var.p (j$ca, ca) * var.p (j$cb, cb)
  j
}

#' @export
joint.cgm.c2e3 = function (c, m, b) joint.cgm.c2e3.full (c, c, m, b, m, m, b, m, b)

#############################################################################
# A common cause with alternative causes (ac1 and ac2) of each of the effects.
#############################################################################
j.cgm.cc2.ac2 = joint.skeleton (c ("c", "aa", "ab", "ea", "eb"))

#' @export
joint.cgm.cc2.ac2 = function (c, m, b, c.a, m.a) {
  j = j.cgm.cc2.ac2
  j$p =
    e.given.icn (j$ea, c (m, m.a), b, j[,c ('c','aa')]) * e.given.icn (j$eb,c (m, m.a), b, j[,c ('c','ab')]) *
    var.p (j$c, c) * var.p (j$aa, c.a) * var.p (j$ab, c.a)
  j
}

#############################################################################
# GRAPHS WITH SIX VARIABLES.
#############################################################################

#############################################################################
# A double c2e1 network. Generic routines.
#############################################################################
j.cgm.c2e1.1 = joint.skeleton (c('wa','wb','x'))
j.cgm.c2e1.2 = joint.skeleton (c('ya','yb','z'))
#' @export
j.cgm.c2e1.c2e1 = joint.skeleton (c (names (j.cgm.c2e1.1), names (j.cgm.c2e1.2)))

# Preallocate query structures for the subnetwok queries.
# Only within-subnetwork joint and conditonal probabilities are generated.
subjoint.skeleton = function (j, j.qu.lab1, j.qu.lab2) {
  joint.query.skeleton (j, max.conditioners=2)
}
q.cgm.c2e1.1 = subjoint.skeleton (j.cgm.c2e1.1, '', 'xxx')
q.cgm.c2e1.2 = subjoint.skeleton (j.cgm.c2e1.2, 'xxx', '')

#' @export
query.cgm.c2e1.c2e1.joint = function (j) {
  stop ('query.cgm.c2e1.c2e1.joint: Not implemented')
  # Compute the queries by marginalizing over each subnetwork.
  j1 = joint.marginalized (j, names (j.cgm.c2e1.1))[rownames (j.cgm.c2e1.1),]
  j2 = joint.marginalized (j, names (j.cgm.c2e1.2))[rownames (j.cgm.c2e1.2),]
  rbind (joint.query.driver (j1, q.cgm.c2e1.1), joint.query.driver (j2, q.cgm.c2e1.2))
}

# Computes the same queries as query.cgm.c2e1.c2e1.joint but from the joints associated with the
# two subnetworks. Potentially faster because it avoids having to marginalize over the large joint.
#' @export
query.cgm.c2e1.c2e1.subjoints = function (j1, j2) {
  names (j1) = c (names (j.cgm.c2e1.1), 'p')
  q1 = joint.query.driver (j1, q.cgm.c2e1.1)
  names (j2) = c (names (j.cgm.c2e1.2), 'p')
  q2 = joint.query.driver (j2, q.cgm.c2e1.2)
  rbind (q1, q2)
}

#############################################################################
# A ic2e1 + cc2e1 network.
#############################################################################
#' @export
joint.cgm.ic2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2) {
  j = j.cgm.c2e1.c2e1
  j$p = e.given.icn (j$x, c (m1, m1), b1, j[,c ('wa', 'wb')]) * var.p (j$wa, c1) * var.p (j$wb, c1) *
    e.given.ccn (j$z, m2, b2, j[,c ('ya', 'yb')]) * var.p (j$ya, c2) * var.p (j$yb, c2)
  j
}

#' @export
query.cgm.ic2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2)
  query.cgm.c2e1.c2e1.subjoints (joint.cgm.ic2e1 (c1, m1, b1), joint.cgm.cc2e1 (c2, m2, b2))

#############################################################################
# A double ic2e1 network.
#############################################################################
#' @export
joint.cgm.ic2e1.ic2e1 = function (c1, m1, b1, c2, m2, b2) {
  j = j.cgm.c2e1.c2e1
  j$p =
    e.given.icn (j$x, c (m1, m1), b1, j[,c ('wa','wb')]) * var.p (j$wa, c1) * var.p (j$wb, c1) *
    e.given.icn (j$z, c (m2, m2), b2, j[,c ('ya','yb')]) * var.p (j$ya, c2) * var.p (j$yb, c2)
  j
}

#' @export
query.cgm.ic2e1.ic2e1 = function (c1, m1, b1, c2, m2, b2)
  query.cgm.c2e1.c2e1.subjoints (joint.cgm.ic2e1 (c1, m1, b1), joint.cgm.ic2e1 (c2, m2, b2))

#############################################################################
# A double cc2e1 network.
#############################################################################
#' @export
joint.cgm.cc2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2) {
  j = j.cgm.c2e1.c2e1
  j$p = e.given.ccn (j$x, m1, b1, j[,c ('wa', 'wb')]) * var.p (j$wa, c1) * var.p (j$wb, c1) *
    e.given.ccn (j$z, m2, b2, j[,c ('ya', 'yb')]) * var.p (j$ya, c2) * var.p (j$yb, c2)
  j
}

#' @export
query.cgm.cc2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2)
  query.cgm.c2e1.c2e1.subjoints (joint.cgm.cc2e1 (c1, m1, b1), joint.cgm.cc2e1 (c2, m2, b2))

#############################################################################
# Same as joint.cc2.ac where the two effects (ea and eb) have a common effect (e).
#############################################################################
j.cgm.cc2.ac2.e = joint.skeleton (c ("c", "aa", "ab", "ea", "eb", "e"))

#' @export
joint.cgm.cc2.ac2.e = function (c, m, b, c.a, m.a, m.e, b.e) {
  j = j.cgm.cc2.ac2.e
  j$p =
    e.given.icn (j$e, c (m.e, m.e), b.e, j[,c ('ea','eb')]) *
    e.given.icn (j$ea, c (m, m.a), b, j[,c ('c','aa')]) * e.given.icn (j$eb, c (m, m.a), b, j[,c ('c','ab')]) *
    var.p (j$c, c) * var.p (j$aa, c.a) * var.p (j$ab, c.a)
  j
}

#############################################################################
# One cause with four effects plus an enabler.
#############################################################################
j.cgm.c1e4en = joint.skeleton (c("c", "en", "ea", "eb", "ec", "ed"))

#' @export
joint.cgm.c1e4en.full = function (c, cen, ma, mb, mc, md, men, ba, bb, bc, bd) {
  j = j.cgm.c1e4en
  j$p =
    e.given.icn (j$ea, c (ma, men), ba, j[,c ('c','en')]) *
    e.given.icn (j$eb, c (mb, men), bb, j[,c ('c','en')]) *
    e.given.icn (j$ec, c (mc, men), bc, j[,c ('c','en')]) *
    e.given.icn (j$ed, c (md, men), bd, j[,c ('c','en')]) *
    var.p (j$c, c) * var.p (j$en, cen)
  j
}

#' @export
joint.cgm.c1e4en = function (c, cen, m, men, b) joint.cgm.c1e4en.full (c, cen, m, m, m, m, men, b, b, b, b)

q.cgm.c1e4en = joint.query.skeleton (j.cgm.c1e4en, max.conditioners=1)
#' @export
query.cgm.c1e4en.joint = function (j) joint.query.driver (j, q.cgm.c1e4en)
#' @export
query.cgm.c1e4en       = function (c, cen, m, men, b) query.cgm.c1e4en.joint (joint.cgm.c1e4en (c, cen, m, men, b))

#############################################################################
# A 2-2-1-1 network
#############################################################################
j.cgm.2211 = joint.skeleton (c("wa", "wb", "xa", "xb", "y", "z"))

#' @export
joint.cgm.2211 = function (c, m, b) {
  j = j.cgm.2211
  j$p =
    e.given.icn (j$z, m, b, j$y) *
    e.given.icn (j$y, c (m, m), b, j[,c ('xa','xb')]) *
    e.given.icn (j$xa, m, b, j$wa) * e.given.icn (j$xb, m, b, j$wb) *
    var.p (j$wa, c) * var.p (j$wb, c)
  j
}

#############################################################################
# GRAPHS WITH SEVEN VARIABLES.
#############################################################################

#############################################################################
# One cause with five effects plus a disabler
#############################################################################
j.cgm.c1e5en = joint.skeleton (c("c", "en", "ea", "eb", "ec", "ed", "ee"))

#' @export
joint.cgm.c1e5en.full = function (c, cen, ma, mb, mc, md, me, men, ba, bb, bc, bd, be) {
  j = j.cgm.c1e5en
  j.c.en = j[,c ('c','en')]
  j$p =
    e.given.icn (j$ea, c (ma, men), ba, j.c.en) *
    e.given.icn (j$eb, c (mb, men), bb, j.c.en) *
    e.given.icn (j$ec, c (mc, men), bc, j.c.en) *
    e.given.icn (j$ed, c (md, men), bd, j.c.en) *
    e.given.icn (j$ee, c (me, men), be, j.c.en) *
    var.p (j$c, c) * var.p (j$en, cen)
  j
}

#' @export
joint.cgm.c1e5en = function (c, cen, m, men, b) joint.cgm.c1e5en.full (c, cen, m, m, m, m, m, men, b, b, b, b, b)

q.cgm.c1e5en = joint.query.skeleton (j.cgm.c1e5en, max.conditioners=1)
#' @export
query.cgm.c1e5en.joint = function (j) joint.query.driver (j, q.cgm.c1e5en)
#' @export
query.cgm.c1e5en       = function (c, cen, m, men, b) query.cgm.c1e5en.joint (joint.cgm.c1e5en (c, cen, m, men, b))

#############################################################################
# A 1-2-2-2 network
#############################################################################
j.cgm.1222 = joint.skeleton (c("w", "xa", "xb", "ya", "yb", "za", "zb"))

#' @export
joint.cgm.1222 = function (c, m, b) {
  j = j.cgm.1222
  j$p = e.given.icn (j$za, m, b, j$ya) * e.given.icn (j$ya, m, b, j$xa) * e.given.icn (j$xa, m, b, j$w) *
    e.given.icn (j$zb, m, b, j$yb) * e.given.icn (j$yb, m, b, j$xb) * e.given.icn (j$xb, m, b, j$w) * var.p (j$w, c)
  j
}

