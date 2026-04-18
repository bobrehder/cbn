#############################################################################
# Routines that return beta-q versions of joints of CGMs.
#
# The q parameter is a quadratic term in a polynomial loglinear model.
# It is is added to the polynomial weights derived from a normal CGM.
#############################################################################
#' @export
quad.energy.function = function (j, q) {
  no.1s = apply (j[,joint.vs (j)], 1, sum) # No. of variables present
  quad.code = poly (no.1s, degree=2)[,2] # Quadratic contrast code
  j$p = quad.code * q
  j
}

# Adds the quadratic energy function to the joint defined by the cgm (j.fun) and its parameters ps.
#' @export
joint.quad.cgm.via.j = function (j, q) {
  j$p = exp (log (j$p) + quad.energy.function (j, q)$p) # Add the quadratic energy term.
  joint.normalized (j)
}

#' @export
joint.quad.cgm = function (j.fun, ps, q)
  joint.quad.cgm.via.j (do.call (j.fun, setNames (ps, NULL)), q)

#############################################################################
# A single link
#############################################################################
#' @export
joint.quad.cgm.c1e1 = function (c, m, b, q) joint.quad.cgm (joint.cgm.c1e1, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.c1e1 = function (c, m, b, q) query.cgm.c1e1.joint (joint.quad.cgm.c1e1 (c, m, b, q))

#############################################################################
# A cause with two effects
#############################################################################
#' @export
joint.quad.cgm.c1e2 = function (c, m, b, q) joint.quad.cgm (joint.cgm.c1e2, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.c1e2 = function (c, m, b, q) query.cgm.c1e2.joint (joint.quad.cgm.c1e2 (c, m, b, q))

#' @export
joint.quad.cgm.c1e2.xy = function (c, m, b, q) {
  j = joint.quad.cgm.c1e2 (c, m, b, q)
  names (j) = c (names (j.cgm.c1e2.xy), 'p')
  j
}

#############################################################################
# An effect (e) with two independent causes (ca and cb).
#############################################################################
#' @export
joint.quad.cgm.ic2e1 = function (c, m, b, q) joint.quad.cgm (joint.cgm.ic2e1, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.ic2e1 = function (c, m, b, q) query.cgm.c2e1.joint (joint.quad.cgm.ic2e1 (c, m, b, q))
#' @export
joint.quad.cgm.ic2e1.full = function (ca, cb, ma, mb, b, q) joint.quad.cgm (joint.cgm.ic2e1.full, as.list (c (ca, cb, ma, mb, b)), q)

#' @export
joint.quad.cgm.ic2e1.xy = function (c, m, b, q) {
  j = joint.quad.cgm.ic2e1 (c, m, b, q)
  names (j) = c (names (j.cgm.c2e1.xy), 'p')
  j
}

#############################################################################
# An effect (e) with two conjunctive causes (ca and cb).
#############################################################################
#' @export
joint.quad.cgm.cc2e1 = function (c, m, b, q) joint.quad.cgm (joint.cgm.cc2e1, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.cc2e1 = function (c, m, b, q) query.cgm.c2e1.joint (joint.quad.cgm.cc2e1 (c, m, b, q))
#' @export
joint.quad.cgm.cc2e1.full = function (ca, cb, ma, mb, b, q) joint.quad.cgm (joint.cgm.cc2e1.full, as.list (c (ca, cb, ma, mb, b)), q)

#' @export
joint.quad.cgm.cc2e1.xy = function (c, m, b, q) {
  j = joint.quad.cgm.cc2e1 (c, m, b, q)
  names (j) = c (names (j.cgm.c2e1.xy), 'p')
  j
}

#############################################################################
# Three element chain
#############################################################################
#' @export
joint.quad.cgm.ch3 = function (c, m, b, q) joint.quad.cgm (joint.cgm.ch3, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.ch3 = function (c, m, b, q) query.cgm.ch3.joint (joint.quad.cgm.ch3 (c, m, b, q))
#############################################################################
# An effect (e) with two conjunctive causes (ca and cb).
#############################################################################
#' @export
joint.quad.cgm.cc2e1 = function (c, m, b, q) joint.quad.cgm (joint.cgm.cc2e1, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.cc2e1 = function (c, m, b, q) query.c2e1.joint (joint.quad.cgm.cc2e1 (c, m, b, q))

#' @export
joint.quad.cgm.cc2e1.full = function (ca, cb, m, b, q) joint.quad.cgm (joint.cgm.cc2e1.full, as.list (c (ca, cb, m, b)), q)
#' @export
query.quad.cgm.cc2e1.full = function (ca, cb, m, b, q) query.c2e1.joint (joint.quad.cgm.cc2e1.full (ca, cb, m, b, q))

#############################################################################
# One cause with three effects.
#############################################################################
#' @export
joint.quad.cgm.c1e3 = function (c, m, b, q) joint.quad.cgm (joint.cgm.c1e3, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.c1e3 = function (c, m, b, q) query.cgm.c1e3.joint (joint.quad.cgm.c1e3 (c, m, b, q))
#' @export
joint.quad.cgm.c1e3.full = function (c, ma, mb, mc, b, q) joint.quad.cgm (joint.cgm.c1e3.full, as.list (c (c, ma, mb, mc, b)), q)

#############################################################################
# An effect (e) with three independent causes (ca, cb, and cc).
#############################################################################
#' @export
joint.quad.cgm.ic3e1 = function (c, m, b, q) joint.quad.cgm (joint.cgm.ic3e1, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.ic3e1 = function (c, m, b, q) query.cgm.ic3e1.joint (joint.quad.cgm.ic3e1 (c, m, b, q))
#' @export
joint.quad.cgm.ic3e1.full = function (ca, cb, cc, ma, mb, mc, b, q) joint.quad.cgm (joint.cgm.ic3e1.full, as.list (c (ca, cb, cc, ma, mb, mc, b)), q)

#############################################################################
# An effect (e) with three independent causes (ca, cb, and cc).
#############################################################################
#' @export
joint.quad.cgm.ch4 = function (c, m, b, q) joint.quad.cgm (joint.cgm.ch4, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.ch4 = function (c, m, b, q) query.cgm.ch4.joint (joint.quad.cgm.ch4 (c, m, b, q))

#############################################################################
# A 212 network
#############################################################################
#' @export
joint.quad.cgm.212 = function (c, m, b, q) joint.quad.cgm (joint.cgm.212, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.212 = function (c, m, b, q) query.cgm.212.joint (joint.quad.cgm.212 (c, m, b, q))

#############################################################################
# A 311 network
#############################################################################
#' @export
joint.quad.cgm.311 = function (c, m, b, q) joint.quad.cgm (joint.cgm.311, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.311 = function (c, m, b, q) query.cgm.311.joint (joint.quad.cgm.311 (c, m, b, q))

#############################################################################
# A 113 network
#############################################################################
#' @export
joint.quad.cgm.113 = function (c, m, b, q) joint.quad.cgm (joint.cgm.113, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.113 = function (c, m, b, q) query.cgm.113.joint (joint.quad.cgm.113 (c, m, b, q))

#############################################################################
# A 122 network
#############################################################################
#' @export
joint.quad.cgm.122 = function (c, m, b, q) joint.quad.cgm (joint.cgm.122, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.122 = function (c, m, b, q) query.cgm.122.joint (joint.quad.cgm.122 (c, m, b, q))

#############################################################################
# A 221 network
#############################################################################
#' @export
joint.quad.cgm.221 = function (c, m, b, q) joint.quad.cgm (joint.cgm.221, as.list (c (c, m, b)), q)
#' @export
query.quad.cgm.221 = function (c, m, b, q) query.cgm.221.joint (joint.quad.cgm.221 (c, m, b, q))

#' @export
joint.quad.cgm.221.bx = function (c, m, b, bx, q) joint.quad.cgm (joint.cgm.221.bx, as.list (c (c, m, b, bx)), q)
#' @export
query.quad.cgm.221.bx = function (c, m, b, bx, q) query.cgm.221.joint (joint.quad.cgm.221.bx (c, m, b, bx, q))

#############################################################################
# A 1222 network
#############################################################################
#' @export
joint.quad.cgm.1222 = function (c, m, b, q) joint.quad.cgm (joint.cgm.1222, as.list (c (c, m, b)), q)
#query.quad.cgm.1222 = function (c, m, b, q) query.cgm.1222.joint (joint.quad.cgm.1222 (c, m, b, q))

#############################################################################
# A 2211 network
#############################################################################
#' @export
joint.quad.cgm.2211 = function (c, m, b, q) joint.quad.cgm (joint.cgm.2211, as.list (c (c, m, b)), q)
#query.quad.cgm.1222 = function (c, m, b, q) query.cgm.1222.joint (joint.quad.cgm.1222 (c, m, b, q))

#############################################################################
# Ic2e1 + cc2e1
#############################################################################
#' @export
joint.quad.cgm.ic2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2, q) {
  ja = joint.quad.cgm (joint.cgm.ic2e1, as.list (c (c1, m1, b1)), q)
  names (ja) = c (names (j.cgm.c2e1.a), 'p')
  jb = joint.quad.cgm (joint.cgm.cc2e1, as.list (c (c2, m2, b2)), q)
  names (jb) = c (names (j.cgm.c2e1.b), 'p')
  merge.independent.joints (list (ja, jb))
}

#' @export
query.quad.cgm.ic2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2, q)
  query.cgm.c2e1.c2e1.subjoints (joint.quad.cgm.ic2e1 (c1, m1, b1, q), joint.quad.cgm.cc2e1 (c2, m2, b2, q))

#############################################################################
# Double Ic2e1
#############################################################################
#' @export
joint.quad.cgm.ic2e1.ic2e1 = function (c1, m1, b1, c2, m2, b2, q) {
  ja = joint.quad.cgm (joint.cgm.ic2e1, as.list (c (c1, m1, b1)), q)
  names (ja) = c (names (j.cgm.c2e1.a), 'p')
  jb = joint.quad.cgm (joint.cgm.ic2e1, as.list (c (c2, m2, b2)), q)
  names (jb) = c (names (j.cgm.c2e1.b), 'p')
  merge.independent.joints (list (ja, jb))
}

#' @export
query.quad.cgm.ic2e1.ic2e1 = function (c1, m1, b1, c2, m2, b2, q)
  query.cgm.c2e1.c2e1.subjoints (joint.quad.cgm.ic2e1 (c1, m1, b1, q), joint.quad.cgm.ic2e1 (c2, m2, b2, q))

#############################################################################
# Double cc2e1
#############################################################################
#' @export
joint.quad.cgm.cc2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2, q) {
  ja = joint.quad.cgm (joint.cgm.cc2e1, as.list (c (c1, m1, b1)), q)
  names (ja) = c (names (j.cgm.c2e1.a), 'p')
  jb = joint.quad.cgm (joint.cgm.cc2e1, as.list (c (c2, m2, b2)), q)
  names (jb) = c (names (j.cgm.c2e1.b), 'p')
  merge.independent.joints (list (ja, jb))
}

#' @export
query.quad.cgm.cc2e1.cc2e1 = function (c1, m1, b1, c2, m2, b2, q)
  query.cgm.c2e1.c2e1.subjoints (joint.quad.cgm.cc2e1 (c1, m1, b1, q), joint.quad.cgm.cc2e1 (c2, m2, b2, q))

