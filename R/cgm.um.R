#############################################################################
# Same as c1e2 with hidden common cause.
#############################################################################
j.cgm.c1e2.um = joint.skeleton (c("u", "c", "ea", "eb"))

#' @export
joint.cgm.c1e2.um = function (c, m, b, u, um) {
  j = j.cgm.c1e2.um
  j$p =
    e.given.icn (j$ea, c (m, um), b, j[,c('c','u')]) * e.given.icn (j$eb, c (m, um), b, j[,c('c','u')]) *
    e.given.icn (j$c, um, c, j$u) * var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.c1e2.um = function (c, m, b, u, um)
  query.cgm.c1e2.joint (joint.cgm.c1e2.um (c, m, b, u, um))

#############################################################################
# Common effect (e) with two independent causes (ica and icb), but with hidden common cause.
#############################################################################
j.cgm.ic2e1.um = joint.skeleton (c ("u", "ca", "cb", "e"))

#' @export
joint.cgm.ic2e1.um.generic.full = function (ca, cb, ma, mb, b, u, um, e.given.icn.fun) {
  j = j.cgm.ic2e1.um
  j$p =
    e.given.icn.fun (j$e, c (um, ma, mb), b, j[,c('u','ca','cb')]) *
    e.given.icn.fun (j$ca, um, ca, j$u) * e.given.icn.fun (j$cb, um, cb, j$u) *
    var.p (j$u, u)
  j = joint.marginalized (j, out='u')
  joint.w.rownames (joint.sorted (j))
}

#joint.cgm.ic2e1.um.generic.compressed = function (c, m, b, u, um, integrate.fun) {
#  c0e0 = 0; c1e0 = 0; c2e0 = 0; c0e1 = 0; c1e1 = 0; c2e1 = 0;
#  # Return joint collapsed over u.
#  for (u.state in 0:1) {
#    u.p =  var.p (u.state, u)                                           # p(u=u.state)
#    c0.p = integrate.fun (0, um, c, u.state)                            # p(ic=0|u=u.state)
#    e0.given.c0 = integrate.fun (0, c (um, m, m), b, c (u.state, 0, 0)) # p(e=0|u=u.state,ica=0,icb=0)
#    c.p = c0.p**2 * u.p                                     # p(u.state,ica=0,icb=0)
#    c0e0 = c0e0 + e0.given.c0       * c.p;
#    c0e1 = c0e1 + (1 - e0.given.c0) * c.p;
#    e0.given.c1 = integrate.fun (0, c (um, m, m), b, c (u.state, 1, 0)) # p(e=0|u=u.state,ica=1,icb=0)
#    c.p = c0.p * (1 - c0.p) * u.p                               # p(u.state,ica=0,icb=1)
#    c1e0 = c1e0 + e0.given.c1       * c.p;
#    c1e1 = c1e1 + (1 - e0.given.c1) * c.p;
#    e0.given.c2 = integrate.fun (0, c (um, m, m), b, c (u.state, 1, 1)) # p(e=0|u=u.state,ica=1,icb=1)
#    c.p = (1 - c0.p)**2 * u.p                                   # p(u.state,ica=1,icb=1)
#    c2e0 = c2e0 + e0.given.c2       * c.p;
#    c2e1 = c2e1 + (1 - e0.given.c2) * c.p;
#  }
#  list (c0e0 = c0e0, c0e1 = c0e1, c1e0 = c1e0, c1e1 = c1e1, c2e0 = c2e0, c2e1 = c2e1)
#}

#' @export
joint.cgm.ic2e1.um = function (c, m, b, u, um)
  joint.cgm.ic2e1.um.generic.full (c, c, m, m, b, u, um, e.given.icn)
#' @export
joint.cgm.ic2e1.um.full = function (ca, cb, ma, mb, b, u, um)
  joint.cgm.ic2e1.um.generic.full (ca, cb, ma, mb, b, u, um, e.given.icn)
#' @export
joint.cgm.ic2e1.um.linear = function (c, m, b, u, um)
  joint.cgm.ic2e1.um.generic.full (c, c, m, m, b, u, um, e.given.icn.linear)
#' @export
joint.cgm.ic2e1.um.linear.full = function (ca, cb, ma, mb, b, u, um) {
  joint.cgm.ic2e1.um.generic.full (ca, cb, ma, mb, b, u, um, e.given.icn.linear) }

#' @export
query.cgm.ic2e1.um             = function (c, m, b, u, um)
  query.cgm.c2e1.joint (joint.cgm.ic2e1.um (c, m, b, u, um))
#' @export
query.cgm.ic2e1.um.full        = function (ca, cb, ma, mb, b, u, um)
  query.cgm.c2e1.joint (joint.cgm.ic2e1.um.full (ca, cb, ma, mb, b, u, um))
#' @export
query.cgm.ic2e1.um.linear      = function (c, m, b, u, um)
  query.cgm.c2e1.joint (joint.cgm.ic2e1.um.linear.compressed (c, m, b, u, um))
#' @export
query.cgm.ic2e1.um.linear.full = function (ca, cb, ma, mb, b, u, um)
  query.cgm.c2e1.joint (joint.cgm.ic2e1.um.linear.full (ca, cb, ma, mb, b, u, um))

#############################################################################
# Common effect (e) with two conjunctive causes (ica and icb), but with hidden common cause.
#############################################################################
j.cgm.cc2e1.um = joint.skeleton (c ("u", "ca", "cb", "e"))

#' @export
joint.cgm.cc2e1.um.generic.full = function (ca, cb, m, b, u, um, e.given.icn.fun, e.given.icn.ccn.fun) {
  j = j.cgm.cc2e1.um
  j$p =
    e.given.icn.ccn.fun (j$e, um, m, b, j$u, j[,c ('ca','cb')]) *
    e.given.icn.fun (j$ca, um, ca, j$u) * e.given.icn.fun (j$cb, um, cb, j$u) *
    var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#joint.cgm.cc2e1.um.generic.compressed = function (c, m, b, u, um, c.fun, e.fun) {
#  c0e0 = 0; c1e0 = 0; c2e0 = 0; c0e1 = 0; c1e1 = 0; c2e1 = 0;
#  # Return joint collapsed over u.
#  for (u.state in 0:1) {
#    u.p =  var.p (u.state, u)                               # p(u=u.state)
#    c0.p = c.fun (0, um, c, u.state)                        # p(ic=0|u=u.state)
#    e0.given.c0 = e.fun (0, um, m, b, u.state, c (0, 0))    # p(e=0|u=u.state,cca=0,ccb=0)
#    c.p = c0.p**2 * u.p                                     # p(u.state,ica=0,icb=0)
#    c0e0 = c0e0 + e0.given.c0       * c.p;
#    c0e1 = c0e1 + (1 - e0.given.c0) * c.p;
#    e0.given.c1 = e.fun (0, um, m, b, u.state, c (1, 0))    # p(e=0|u=u.state,cca=1,ccb=0)
#    c.p = c0.p * (1 - c0.p) * u.p                           # p(u.state,cca=0,ccb=1)
#    c1e0 = c1e0 + e0.given.c1       * c.p;
#    c1e1 = c1e1 + (1 - e0.given.c1) * c.p;
#    e0.given.c2 = e.fun (0, um, m, b, u.state, c (1, 1))    # p(e=0|u=u.state,ica=1,icb=1)
#    c.p = (1 - c0.p)**2 * u.p                               # p(u.state,cca=1,ccb=1)
#    c2e0 = c2e0 + e0.given.c2       * c.p;
#    c2e1 = c2e1 + (1 - e0.given.c2) * c.p;
#  }
#  list (c0e0 = c0e0, c0e1 = c0e1, c1e0 = c1e0, c1e1 = c1e1, c2e0 = c2e0, c2e1 = c2e1)
#}

#' @export
joint.cgm.cc2e1.um = function (c, m, b, u, um)
  joint.cgm.cc2e1.um.generic.full (c, c, m, b, u, um, e.given.icn, e.given.icn.ccn)
#' @export
joint.cgm.cc2e1.um.full = function (ca, cb, m, b, u, um)
  joint.cgm.cc2e1.um.generic.full (ca, cb, m, b, u, um, e.given.icn, e.given.icn.ccn)
#' @export
joint.cgm.cc2e1.um.linear = function (c, m, b, u, um)
  joint.cgm.cc2e1.um.generic.full (c, c, m, b, u, um, e.given.icn.linear, e.given.icn.ccn.linear)
#' @export
joint.cgm.cc2e1.um.linear.full = function (ca, cb, m, b, u, um) {
  joint.cgm.cc2e1.um.generic.full (ca, cb, m, b, u, um, e.given.icn.linear, e.given.icn.ccn.linear) }

#' @export
query.cgm.cc2e1.um             = function (c, m, b, u, um)
  query.c2e1.joint (joint.cgm.cc2e1.um (c, m, b, u, um))
#' @export
query.cgm.cc2e1.um.full        = function (ca, cb, m, b, u, um)
  query.c2e1.joint (joint.cgm.cc2e1.um.full (ca, cb, m, b, u, um))
#' @export
query.cgm.cc2e1.um.linear      = function (c, m, b, u, um)
  query.c2e1.joint (joint.cgm.cc2e1.um.linear (c, m, b, u, um))
#' @export
query.cgm.cc2e1.um..linearfull = function (ca, cb, m, b, u, um)
  query.c2e1.joint (joint.cgm.cc2e1.um.linear.full (ca, cb, m, b, u, um))

#############################################################################
# Same as c1e3 but with hidden common cause.
#############################################################################
j.cgm.c1e3.um = joint.skeleton (c("u", "c", "ea", "eb", "ec"))

#' @export
joint.cgm.c1e3.um = function (c, m, b, u, um) {
  j = j.cgm.c1e3.um
  j$p =
    e.given.icn (j$ea, c (m, um), b, j[,c('c','u')]) *
    e.given.icn (j$eb, c (m, um), b, j[,c('c','u')]) *
    e.given.icn (j$ec, c (m, um), b, j[,c('c','u')]) *
    e.given.icn (j$c, um, c, j$u) * var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.c1e3.um = function (c, m, b, u, um)
  query.cgm.c1e3.joint (joint.cgm.c1e3.um (c, m, b, u, um))

#############################################################################
# Same as ic3e1 but with hidden common cause.
#############################################################################
j.cgm.ic3e1.um = joint.skeleton (c("u", "ca", "cb", "cc", "e"))

#' @export
joint.cgm.ic3e1.um = function (c, m, b, u, um) {
  j = j.cgm.ic3e1.um
  j$p =
    e.given.icn (j$e, c (m, m, m, um), b, j[,c('ca','cb','cc','um')]) *
    e.given.icn (j$ca, um, c, j$u) * e.given.icn (j$cb, um, c, j$u) * e.given.icn (j$cc, um, c, j$u) *
    var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.ic3e1.um = function (c, m, b, u, um)
  query.cgm.ic3e1.joint (joint.cgm.ic3e1.um (c, m, b, u, um))

#############################################################################
# Same as ch3 but with hidden common cause.
#############################################################################
j.cgm.ch3.um = joint.skeleton (c ("u", "r", "i", "t"))

#' @export
joint.cgm.ch3.um = function (c, m, b, u, um) {
  j = j.cgm.ch3.um
  j$p =
    e.given.icn (j$t, c (m, um), b, j[,c('i','u')]) *
    e.given.icn (j$i, c (m, um), b, j[,c('r','u')]) *
    e.given.icn (j$r, um, c, j$u) * var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.ch3.um = function (c, m, b, u, um)
  query.cgm.ch3.joint (joint.cgm.ch3.um (c, m, b, u, um))

#############################################################################
# Same as ch4 but with hidden common cause.
#############################################################################
j.cgm.ch4.um = joint.skeleton (c ("u", "w", "x", "y", "z"))

#' @export
joint.cgm.ch4.um = function (c, m, b, u, um) {
  j = j.cgm.ch4.um
  j$p =
    e.given.icn (j$z, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$y, c (m, um), b, j[,c('x','u')]) *
    e.given.icn (j$x, c (m, um), b, j[,c('w','u')]) *
    e.given.icn (j$w, um, c, j$u) * var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.ch4.um = function (c, m, b, u, um)
  query.cgm.ch4.joint (joint.cgm.ch4.um (c, m, b, u, um))

#############################################################################
# A 2-1-2 network with hidden common cause.
#############################################################################
j.cgm.212.um = joint.skeleton (c("u", "xa", "xb", "y", "za", "zb"))

#' @export
joint.cgm.212.um = function (c, m, b, u, um) {
  j = j.cgm.212.um
  j$p =
    e.given.icn (j$za, c (m, um), b, j[,c('y','u')]) * e.given.icn (j$zb, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$y, c (m, m, um), b, j[,c('xa','xb','u')]) *
    e.given.icn (j$xa, um, c, j$u) * e.given.icn (j$xb, um, c, j$u) *
    var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.212.um = function (c, m, b, u, um)
  query.cgm.212.joint (joint.cgm.212.um (c, m, b, u, um))

#############################################################################
# A 3-1-1 network with hidden common cause.
#############################################################################
j.cgm.311.um = joint.skeleton (c("u", "xa", "xb", "xc", "y", "z"))

#' @export
joint.cgm.311.um = function (c, m, b, u, um) {
  j = j.cgm.311.um
  j$p =
    e.given.icn (j$z, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$y, c (m, m, m, um), b, j[,c('xa','xb','xc','u')]) *
    e.given.icn (j$xa, um, c, j$u) * e.given.icn (j$xb, um, c, j$u) * e.given.icn (j$xc, um, c, j$u) *
    var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.311.um = function (c, m, b, u, um)
  query.cgm.311.joint (joint.cgm.311.um (c, m, b, u, um))

#############################################################################
# A 1-1-3 network with hidden common cause.
#############################################################################
j.cgm.113.um = joint.skeleton (c("u", "x", "y", "za", "zb", "zc"))

#' @export
joint.cgm.113.um = function (c, m, b, u, um) {
  j = j.cgm.113.um
  j$p =
    e.given.icn (j$za, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$zb, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$zc, c (m, um), b, j[,c('y','u')]) *
    e.given.icn (j$y, c (m, um), b, j[,c('x','u')]) * e.given.icn (j$x, um, c, j$u) *
    var.p (j$u, u)
  joint.marginalized (j, out='u')
}

#' @export
query.cgm.113.um = function (c, m, b, u, um)
  query.cgm.113.joint (joint.cgm.113.um (c, m, b, u, um))
