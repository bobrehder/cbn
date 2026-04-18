source ("R/plib.R")

#############################################################################
# Versions of common cause, common effect, and chain networks with common
# names: x, ya, and yb. x is the "middle" variable.
#############################################################################

#############################################################################
# Common cause
#############################################################################
j.cgm.c1e2.xy = joint.skeleton (c ('x','ya','yb'))

#' @export
c1e2.xy.named = function (j) {
  names (j) = c (names (j.cgm.c1e2.xy), 'p')
  j
}

#' @export
joint.cgm.c1e2.xy             = function (c, m, b)             c1e2.xy.named (joint.cgm.c1e2 (c, m, b))
#' @export
joint.cgm.c1e2.xy.full        = function (c, ma, mb, ba,  bb)  c1e2.xy.named (joint.cgm.c1e2.full (c, ma, mb, ba, bb))
#' @export
joint.cgm.c1e2.xy.linear      = function (c, w, w0)            c1e2.xy.named (joint.cgm.c1e2.linear.full (c, w, w, w0, w0))
#' @export
joint.cgm.c1e2.xy.linear.full = function (c, wa, wb, wa0, wb0) c1e2.xy.named (joint.cgm.c1e2.linear.full (c, wa, wb, wa0, wb0))

q.cgm.c1e2.xy = joint.query.skeleton (j.cgm.c1e2.xy, max.conditioners=2)
#' @export
query.cgm.c1e2.xy.joint = function (j) joint.query.driver (j, q.cgm.c1e2.xy)
#' @export
query.cgm.c1e2.xy = function (c, m, b) query.cgm.c1e2.xy.joint (joint.cgm.c1e2.xy (c, m, b))

#############################################################################
# Chain: YA, X, YB
#############################################################################
j.cgm.ch3.xy = joint.skeleton (c ('ya','x','yb'))

#' @export
ch3.xy.named = function (j) {
  names (j) = c (names (j.cgm.ch3.xy), 'p')
  j
}

#' @export
joint.cgm.ch3.xy             = function (c, m, b)             ch3.xy.named (joint.cgm.ch3 (c, m, b))
#' @export
joint.cgm.ch3.xy.full        = function (c, ma, ba,  mb, bb)  ch3.xy.named (joint.cgm.ch3.full (c, ma, ba, mb, bb))
#' @export
joint.cgm.ch3.xy.linear.full = function (c, wa, w0a, wb, w0b) ch3.xy.named (joint.cgm.ch3.linear.full (c, wa, w0a, wb, w0b))

q.cgm.ch3.xy = joint.query.skeleton (j.cgm.ch3.xy, max.conditioners=2)
#' @export
query.cgm.ch3.xy.joint = function (j) joint.query.driver (j, q.cgm.ch3.xy)
#' @export
query.cgm.ch3.xy = function (c, m, b) query.cgm.ch3.xy.joint (joint.cgm.ch3.xy (c, m, b))

#############################################################################
# Chain: X, Y, Z
#############################################################################
j.cgm.ch3.xyz = joint.skeleton (c ('x','y','z'))

#' @export
ch3.xyz.named = function (j) {
  names (j) = c (names (j.cgm.ch3.xyz), 'p')
  j
}

#' @export
joint.cgm.ch3.xyz             = function (c, m, b)             ch3.xyz.named (joint.cgm.ch3 (c, m, b))
#' @export
joint.cgm.ch3.xyz.full        = function (c, ma, ba,  mb, bb)  ch3.xyz.named (joint.cgm.ch3.full (c, ma, ba, mb, bb))
#' @export
joint.cgm.ch3.xyz.linear.full = function (c, wa, w0a, wb, w0b) ch3.xyz.named (joint.cgm.ch3.linear.full (c, wa, w0a, wb, w0b))

q.cgm.ch3.xyz = joint.query.skeleton (j.cgm.ch3.xyz, max.conditioners=2)
#' @export
query.cgm.ch3.xyz.joint = function (j) joint.query.driver (j, q.cgm.ch3.xyz)
#' @export
query.cgm.ch3.xyz = function (c, m, b) query.cgm.ch3.xyz.joint (joint.cgm.ch3.xyz (c, m, b))

#############################################################################
# Common effect with independent causes
#############################################################################
j.cgm.c2e1.xy = joint.skeleton (c ('ya','yb','x'))

#' @export
c2e1.xy.named = function (j) {
  names (j) = c (names (j.cgm.c2e1.xy), 'p')
  j
}

#' @export
joint.cgm.ic2e1.xy             = function (c, m, b)            c2e1.xy.named (joint.cgm.ic2e1 (c, m, b))
#' @export
joint.cgm.ic2e1.xy.full        = function (ca, cb, ma, mb, b)  c2e1.xy.named (joint.cgm.ic2e1.full (ca, cb, ma, mb, b))
#' @export
joint.cgm.ic2e1.xy.linear      = function (c, w, w0)           c2e1.xy.named (joint.cgm.ic2e1.linear.full (c, c, w, w, w0))
#' @export
joint.cgm.ic2e1.xy.linear.full = function (ca, cb, wa, wb, w0) c2e1.xy.named (joint.cgm.ic2e1.linear.full (ca, cb, wa, wb, w0))

q.cgm.ic2e1.xy = joint.query.skeleton (j.cgm.c2e1.xy, max.conditioners=2)
#' @export
query.cgm.ic2e1.xy.joint = function (j) joint.query.driver (j, q.cgm.ic2e1.xy)
#' @export
query.cgm.ic2e1.xy = function (c, m, b) query.cgm.ic2e1.xy.joint (joint.cgm.ic2e1.xy (c, m, b))

#############################################################################
# Common effect with conjunctive causes
#############################################################################
# A version with alternative variable names (cause = 'x', effects = 'ya' and 'yb').
#' @export
joint.cgm.cc2e1.xy = function (c, m, b) c2e1.xy.named (joint.cgm.cc2e1 (c, m, b))
#' @export
joint.cgm.cc2e1.xy.full        = function (ca, cb, m, b)  c2e1.xy.named (joint.cgm.cc2e1.full (ca, cb, m, b))
#' @export
joint.cgm.cc2e1.xy.linear = function (c, w, w0) c2e1.xy.named (joint.cgm.cc2e1.linear (c, w, w0))
#' @export
joint.cgm.cc2e1.xy.linear.full = function (ca, cb, w, w0) c2e1.xy.named (joint.cgm.cc2e1.linear.full (ca, cb, w, w0))

q.cgm.cc2e1.xy = joint.query.skeleton (j.cgm.c2e1.xy, max.conditioners=2)
#' @export
query.cgm.cc2e1.xy.joint = function (j) joint.query.driver (j, q.cgm.cc2e1.xy)
#' @export
query.cgm.cc2e1.xy = function (c, m, b) query.cgm.cc2e1.xy.joint (joint.cgm.cc2e1.xy (c, m, b))

#############################################################################
# Common effect with causes with independent and interactive effects.
#############################################################################
#' @export
joint.cgm.xc2e1.xy = function (c, mi, mcc, b) c2e1.xy.named (joint.cgm.xc2e1 (c, mi, mcc, b))
#' @export
joint.cgm.xc2e1.xy.full        = function (ca, cb, mi, mcc, b)  c2e1.xy.named (joint.cgm.xc2e1.full (ca, cb, mi, mcc, b))
#' @export
joint.cgm.xc2e1.xy.linear = function (c, wi, wcc, w0) c2e1.xy.named (joint.cgm.xc2e1.linear (c, wi, wcc, w0))
#' @export
joint.cgm.xc2e1.xy.linear.full = function (ca, cb, wa, wb, wcc, w0) c2e1.xy.named (joint.cgm.xc2e1.linear.full (ca, cb, wa, wb, wcc, w0))

q.cgm.xc2e1.xy = joint.query.skeleton (j.cgm.c2e1.xy, max.conditioners=2)
#' @export
query.cgm.xc2e1.xy.joint = function (j) joint.query.driver (j, q.cgm.xc2e1.xy)
#' @export
query.cgm.xc2e1.xy = function (c, mi, mcc, b) query.cgm.xc2e1.xy.joint (joint.cgm.xc2e1.xy (c, mi, mcc, b))

#############################################################################
# Versions of common cause, common effect, and chain networks with common
# names: x, y, and z. z is the "middle" variable.
#############################################################################

#############################################################################
# Common cause
#############################################################################
#' @export
joint.cgm.c1e2.xyz = function (c, m, b) {
  j = joint.cgm.c1e2 (c, m, b)
  names (j) = c ('z','x','y','p')
  canonicalized.joint (j)
}

#############################################################################
# Common effect with independent causes
#############################################################################
#' @export
joint.cgm.ic2e1.xyz = function (c, m, b) {
  j = joint.cgm.ic2e1 (c, m, b)
  names (j) = c ('x','y','z','p')
  j
}

#############################################################################
# Chain
#############################################################################
#' @export
joint.cgm.ch3.xyz.old = function (c, m, b) {
  j = joint.cgm.ch3 (c, m, b)
  names (j) = c ('x','z','y','p')
  canonicalized.joint (j)
}



