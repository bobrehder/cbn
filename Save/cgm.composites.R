#############################################################################
# C1E3 + C1E3 Composite Model (One with weak ("w") causal links, one with strong ("s").)
#############################################################################
# Common parameters across tasks and separate parameters and the two networks ("w" and "s").
#' @export
query.cgm.double.c1e3 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  w.q = query.cgm.c1e3 (c.w, m.w, b.w); w.q$str = "w"
  s.q = query.cgm.c1e3 (c.s, m.s, b.s); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# IC2 + CC2 Composite Model
#############################################################################
# Common parameters across tasks and separate parameters and the two networks ("i" and "c").
#' @export
joint.cgm.ic2e1.cc2e1 = function (ci, mi, bi, cc, mc, bc) {
  ji = joint.cgm.ic2e1 (ci, mi, bi); names (ji) = c ("ica", "icb", "ie", "p")
  jc = joint.cgm.cc2e1 (cc, mc, bc); names (jc) = c ("cca", "ccb", "ee", "p")
  merge.independent.joints (list (ji, jc))
}

#' @export
query.cgm.ic2e1.cc2e1.joint = function (j) { stop ("Not implemented.") }

#' @export
query.cgm.ic2e1.cc2e1 = function (ci, mi, bi, cc, mc, bc) {
  qi = query.cgm.ic2e1 (ci, mi, bi); qi$net = "i"
  qc = query.cgm.cc2e1 (cc, mc, bc); qc$net = "c"
  q = rbind (qi, qc)
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across tasks and separate parameters and the two networks ("i" and "c").
#' @export
query.cgm.ic2e1.cc2e1.linear = function (ci, mi, bi, cc, mc, bc) {
  cc.q = query.cgm.cc2e1.linear (cc, mc, bc); cc.q$net = "c"
  ic.q = query.cgm.ic2e1.linear (ci, mi, bi); ic.q$net = "i"
  q = as.data.frame (rbind (cc.q, ic.q))
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across networks and separate parameters for each task.
#' @export
query.cgm.ic2e1.cc2e1.task = function (c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f) {
  query.cgm.ic2e1.cc2e1.full (c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f, c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f)
}

# Separate parameters for each task and each network.
#' @export
query.cgm.ic2e1.cc2e1.full = function (c.p.i, m.p.i, b.p.i, c.c.i, m.c.i, b.c.i, c.f.i, m.f.i, b.f.i,
                                       c.p.c, m.p.c, b.p.c, c.c.c, m.c.c, b.c.c, c.f.c, m.f.c, b.f.c) {
  cc.q.p = query.cgm.cc2e1 (c.p.c, m.p.c, b.p.c); cc.q.p = subset(cc.q.p, cc.q.p$task == "p")
  cc.q.c = query.cgm.cc2e1 (c.c.c, m.c.c, b.c.c); cc.q.c = subset(cc.q.c, cc.q.c$task == "c")
  cc.q.f = query.cgm.cc2e1 (c.f.c, m.f.c, b.f.c); cc.q.f = subset(cc.q.f, cc.q.f$task == "f")
  cc.q   = rbind (cc.q.p, cc.q.c, cc.q.f); cc.q$net = "c"

  ic.q.p = query.cgm.ic2e1 (c.p.i, m.p.i, b.p.i); ic.q.p = subset(ic.q.p, ic.q.p$task == "p")
  ic.q.c = query.cgm.ic2e1 (c.c.i, m.c.i, b.c.i); ic.q.c = subset(ic.q.c, ic.q.c$task == "c")
  ic.q.f = query.cgm.ic2e1 (c.f.i, m.f.i, b.f.i); ic.q.f = subset(ic.q.f, ic.q.f$task == "f")
  ic.q   = rbind (ic.q.p, ic.q.c, ic.q.f); ic.q$net = "i"

  q = rbind (cc.q, ic.q)
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# CC2 + CC2 Composite Model (One with weak ("w") causal links, one with strong ("s").)
#############################################################################
# Common parameters across tasks and separate parameters and the two networks ("w" and "s").
#' @export
joint.cgm.double.cc2e1 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  jw = joint.cgm.cc2e1 (c.w, m.w, b.w); names (ji) = c ("wca", "wcb", "we", "p")
  js = joint.cgm.cc2e1 (c.s, m.s, b.s); names (jc) = c ("sca", "scb", "se", "p")
  merge.independent.joints (list (jw, js))
}

#' @export
query.cgm.double.cc2e1 = function (j) { stop ("Not implemented.") }

#' @export
query.cgm.double.cc2e1 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  w.q = query.cgm.cc2e1 (c.w, m.w, b.w); w.q$str = "w"
  s.q = query.cgm.cc2e1 (c.s, m.s, b.s); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across tasks and separate parameters and the two networks ("w" and "s").
#' @export
query.cgm.double.cc2e1.linear = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  w.q = query.cgm.cc2e1.linear (c.w, m.w, b.w); w.q$str = "w"
  s.q = query.cgm.cc2e1.linear (c.s, m.s, b.s); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Separate parameters for each task and each network.
#' @export
query.cgm.double.cc2e1.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                        c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s) {
  w.q.p = query.cgm.cc2e1 (c.p.w, m.p.w, b.p.w); w.q.p = subset(w.q.p, w.q.p$task == "p")
  w.q.c = query.cgm.cc2e1 (c.c.w, m.c.w, b.c.w); w.q.c = subset(w.q.c, w.q.c$task == "c")
  w.q.f = query.cgm.cc2e1 (c.f.w, m.f.w, b.f.w); w.q.f = subset(w.q.f, w.q.f$task == "f")
  w.q   = rbind (w.q.p, w.q.c, w.q.f); w.q$str = "w"
  s.q.p = query.cgm.cc2e1 (c.p.s, m.p.s, b.p.s); s.q.p = subset(s.q.p, s.q.p$task == "p")
  s.q.c = query.cgm.cc2e1 (c.c.s, m.c.s, b.c.s); s.q.c = subset(s.q.c, s.q.c$task == "c")
  s.q.f = query.cgm.cc2e1 (c.f.s, m.f.s, b.f.s); s.q.f = subset(s.q.f, s.q.f$task == "f")
  s.q   = rbind (s.q.p, s.q.c, s.q.f); s.q$str = "s"

  q = as.data.frame (rbind (w.q, s.q))
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# IC2 + IC2 Composite Model (One with weak ("w") causal links, one with strong ("s").)
############################################################################
# Common parameters across tasks, separate parameters and the two networks ("w" and "s").
#' @export
joint.cgm.double.ic2e1 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  jw = joint.cgm.ic2e1 (c.w, m.w, b.w); names (ji) = c ("wca", "wcb", "we", "p")
  js = joint.cgm.ic2e1 (c.s, m.s, b.s); names (jc) = c ("sca", "scb", "se", "p")
  merge.independent.joints (list (jw, js))
}

#' @export
query.cgm.double.ic2e1 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  w.q = query.cgm.ic2e1 (c.w, m.w, b.w); w.q$str = "w"
  s.q = query.cgm.ic2e1 (c.s, m.s, b.s); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.ic2e1.linear = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  w.q = query.cgm.ic2e1.linear (c.w, m.w, b.w); w.q$str = "w"
  s.q = query.cgm.ic2e1.linear (c.s, m.s, b.s); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Separate parameters for each task and and the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                        c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s) {
  w.q.p = query.cgm.ic2e1 (c.p.w, m.p.w, b.p.w); w.q.p = subset(w.q.p, w.q.p$task == "p")
  w.q.c = query.cgm.ic2e1 (c.c.w, m.c.w, b.c.w); w.q.c = subset(w.q.c, w.q.c$task == "c")
  w.q.f = query.cgm.ic2e1 (c.f.w, m.f.w, b.f.w); w.q.f = subset(w.q.f, w.q.f$task == "f")
  w.q   = rbind (w.q.p, w.q.c, w.q.f); w.q$str = "w"
  s.q.p = query.cgm.ic2e1 (c.p.s, m.p.s, b.p.s); s.q.p = subset(s.q.p, s.q.p$task == "p")
  s.q.c = query.cgm.ic2e1 (c.c.s, m.c.s, b.c.s); s.q.c = subset(s.q.c, s.q.c$task == "c")
  s.q.f = query.cgm.ic2e1 (c.f.s, m.f.s, b.f.s); s.q.f = subset(s.q.f, s.q.f$task == "f")
  s.q   = rbind (s.q.p, s.q.c, s.q.f); s.q$str = "s"

  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# Double IC2 + double CC2 Composite Model (Each pair has a "weak" and "strong" version.)
############################################################################
# Common parameters across tasks, separate parameters and the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.cc2e1 = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  ic.q = query.cgm.double.ic2e1 (c.w, m.w, b.w, c.s, m.s, b.s); ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1 (c.w, m.w, b.w, c.s, m.s, b.s); cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.ic2e1.cc2e1.linear = function (c.w, m.w, b.w, c.s, m.s, b.s) {
  ic.q = query.cgm.double.ic2e1.linear (c.w, m.w, b.w, c.s, m.s, b.s); ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1.linear (c.w, m.w, b.w, c.s, m.s, b.s); cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

# Separate parameters for each task and the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.cc2e1.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                              c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s) {
  ic.q = query.cgm.double.ic2e1.full (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                      c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s);
  ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1.full (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                      c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s);
  cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# IC2 + CC2 + Underlying Mechanism Composite Model
#############################################################################
#' @export
joint.cgm.ic2e1.cc2e1.u1um1.full = function (cia, cib, mia, mib, bi, cca, ccb, mc, bc, u, um) {
  j = joint.skeleton (c("u", "cia", "cib", "ei", "cca", "ccb", "ec"))
  j$p =
    i.given.icn    (j$ei, c (um, mia, mib), bi, j[,c ('u','cia','cib')]) *
    e.given.ic1cc2 (j$ec, um, mc, bc, j$u, j$cca, j$ccb) *
    i.given.icn (j$cia, um, cia, j$u) *
    i.given.icn (j$cib, um, cia, j$u) *
    i.given.icn (j$cca, um, ccb, j$u) *
    i.given.icn (j$ccb, um, ccb, j$u) *
    var.p (j$u, u)
  j = marginalized.joint (j, out = "u")
  rownames (j) = interaction (j$cia, j$cib, j$ei, j$cca, j$ccb, j$ec)
  sort.joint (j)
}

# Common parameters across tasks, separate parameters for the two networks ("i" and "c")..
#' @export
query.cgm.ic2e1.cc2e1.um = function (ci, mi, bi, cc, mc, bc, u, um) {
  cc.q = query.cgm.cc2e1.u1um1 (cc, mc, bc, u, um); cc.q$net = "c"
  ic.q = query.cgm.ic2e1.u1um1 (ci, mi, bi, u, um); ic.q$net = "i"
  q = (rbind (cc.q, ic.q))
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.ic2e1.cc2e1.um.linear = function (ci, mi, bi, cc, mc, bc, u, um) {
  cc.q = query.cgm.cc2e1.u1um1.linear (cc, mc, bc, u, um); cc.q$net = "c"
  ic.q = query.cgm.ic2e1.u1um1.linear (ci, mi, bi, u, um); ic.q$net = "i"
  q = (rbind (cc.q, ic.q))
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across networks, separate parameters for tasks.
#' @export
query.cgm.ic2e1.cc2e1.um.task = function (c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f, u, um) {
  query.cgm.ic2e1.cc2e1.um.full (c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f, c.p, m.p, b.p, c.c, m.c, b.c, c.f, m.f, b.f, u, um)
}

# Separate parameters for tasks and the two networks ("i" and "c").
#' @export
query.cgm.ic2e1.cc2e1.um.full = function (c.p.i, m.p.i, b.p.i, c.c.i, m.c.i, b.c.i, c.f.i, m.f.i, b.f.i,
                                          c.p.c, m.p.c, b.p.c, c.c.c, m.c.c, b.c.c, c.f.c, m.f.c, b.f.c, u, um.i, um.c) {
  query.cgm.ic2e1.cc2e1.um.extra.full (c.p.i, m.p.i, b.p.i, c.c.i, m.c.i, b.c.i, c.f.i, m.f.i, b.f.i,
                                       c.p.c, m.p.c, b.p.c, c.c.c, m.c.c, b.c.c, c.f.c, m.f.c, b.f.c, u, u, u, um.i, um.i, um.i, um.c, um.c, um.c)
}

# Separate parameters for tasks and the two networks ("i" and "c") PLUS seperate um parameter for each task.
#' @export
query.cgm.ic2e1.cc2e1.um.extra.full = function (c.p.i, m.p.i, b.p.i, c.c.i, m.c.i, b.c.i, c.f.i, m.f.i, b.f.i,
                                                c.p.c, m.p.c, b.p.c, c.c.c, m.c.c, b.c.c, c.f.c, m.f.c, b.f.c,
                                                u.p, u.c, u.f, um.p.i, um.c.i, um.f.i, um.p.c, um.c.c, um.f.c) {
  cc.q.p = query.cgm.cc2e1.u1um1 (c.p.c, m.p.c, b.p.c, u.p, um.p.c); cc.q.p = subset(cc.q.p, cc.q.p$task == "p")
  cc.q.c = query.cgm.cc2e1.u1um1 (c.c.c, m.c.c, b.c.c, u.c, um.c.c); cc.q.c = subset(cc.q.c, cc.q.c$task == "c")
  cc.q.f = query.cgm.cc2e1.u1um1 (c.f.c, m.f.c, b.f.c, u.f, um.f.c); cc.q.f = subset(cc.q.f, cc.q.f$task == "f")
  cc.q   = rbind (cc.q.p, cc.q.c, cc.q.f); cc.q$net = "c"

  ic.q.p = query.cgm.ic2e1.u1um1 (c.p.i, m.p.i, b.p.i, u.p, um.p.i); ic.q.p = subset(ic.q.p, ic.q.p$task == "p")
  ic.q.c = query.cgm.ic2e1.u1um1 (c.c.i, m.c.i, b.c.i, u.c, um.c.i); ic.q.c = subset(ic.q.c, ic.q.c$task == "c")
  ic.q.f = query.cgm.ic2e1.u1um1 (c.f.i, m.f.i, b.f.i, u.f, um.f.i); ic.q.f = subset(ic.q.f, ic.q.f$task == "f")
  ic.q   = rbind (ic.q.p, ic.q.c, ic.q.f); ic.q$net = "i"

  q = rbind (cc.q, ic.q)
  rownames (q) = interaction (q$task, q$net, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# Double CC2 + Underlying Mechanism Composite Model
#############################################################################
# Common parameters across tasks, separate parameters for the two networks ("w" and "s").
#' @export
query.cgm.double.cc2e1.um = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  w.q = query.cgm.cc2e1.u1um1 (c.w, m.w, b.w, u, um); w.q$str = "w"
  s.q = query.cgm.cc2e1.u1um1 (c.s, m.s, b.s, u, um); s.q$str = "s"
  q = as.data.frame (rbind (w.q, s.q))
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across tasks, separate parameters for the two networks ("w" and "s").
#' @export
query.cgm.double.cc2e1.um.linear = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  w.q = query.cgm.cc2e1.u1um1.linear (c.w, m.w, b.w, u, um); w.q$str = "w"
  s.q = query.cgm.cc2e1.u1um1.linear (c.s, m.s, b.s, u, um); s.q$str = "s"
  q = as.data.frame (rbind (w.q, s.q))
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}
# Separate parameters for tasks and the two networks ("w" and "s").
#' @export
query.cgm.double.cc2e1.um.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                           c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s,
                                           u.p, u.c, u.f, um.p.w, um.c.w, um.f.w, um.p.s, um.c.s, um.f.s) {
  w.q.p = query.cgm.cc2e1.u1um1 (c.p.w, m.p.w, b.p.w, u.p, um.p.w); w.q.p = subset(w.q.p, w.q.p$task == "p")
  w.q.c = query.cgm.cc2e1.u1um1 (c.c.w, m.c.w, b.c.w, u.c, um.c.w); w.q.c = subset(w.q.c, w.q.c$task == "c")
  w.q.f = query.cgm.cc2e1.u1um1 (c.f.w, m.f.w, b.f.w, u.f, um.f.w); w.q.f = subset(w.q.f, w.q.f$task == "f")
  w.q   = rbind (w.q.p, w.q.c, w.q.f); w.q$str = "w"
  s.q.p = query.cgm.cc2e1.u1um1 (c.p.s, m.p.s, b.p.s, u.p, um.p.s); s.q.p = subset(s.q.p, s.q.p$task == "p")
  s.q.c = query.cgm.cc2e1.u1um1 (c.c.s, m.c.s, b.c.s, u.c, um.c.s); s.q.c = subset(s.q.c, s.q.c$task == "c")
  s.q.f = query.cgm.cc2e1.u1um1 (c.f.s, m.f.s, b.f.s, u.f, um.f.s); s.q.f = subset(s.q.f, s.q.f$task == "f")
  s.q   = rbind (s.q.p, s.q.c, s.q.f); s.q$str = "s"

  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# Double IC2 + Underlying Mechanism Composite Model
#############################################################################
# Common parameters across tasks, separate parameters for the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.um = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  w.q = query.cgm.ic2e1.u1um1 (c.w, m.w, b.w, u, um); w.q$str = "w"
  s.q = query.cgm.ic2e1.u1um1 (c.s, m.s, b.s, u, um); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Common parameters across tasks, separate parameters for the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.um.linear = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  w.q = query.cgm.ic2e1.u1um1.linear (c.w, m.w, b.w, u, um); w.q$str = "w"
  s.q = query.cgm.ic2e1.u1um1.linear (c.s, m.s, b.s, u, um); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

# Separate parameters for tasks and the two networks ("w" and "s").
#' @export
query.cgm.double.ic2e1.um.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                           c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s,
                                           u.p, u.c, u.f, um.p.w, um.c.w, um.f.w, um.p.s, um.c.s, um.f.s) {
  w.q.p = query.cgm.ic2e1.u1um1 (c.p.w, m.p.w, b.p.w, u.p, um.p.w); w.q.p = subset(w.q.p, w.q.p$task == "p")
  w.q.c = query.cgm.ic2e1.u1um1 (c.c.w, m.c.w, b.c.w, u.c, um.c.w); w.q.c = subset(w.q.c, w.q.c$task == "c")
  w.q.f = query.cgm.ic2e1.u1um1 (c.f.w, m.f.w, b.f.w, u.f, um.f.w); w.q.f = subset(w.q.f, w.q.f$task == "f")
  w.q   = rbind (w.q.p, w.q.c, w.q.f); w.q$str = "w"
  s.q.p = query.cgm.ic2e1.u1um1 (c.p.s, m.p.s, b.p.s, u.p, um.p.s); s.q.p = subset(s.q.p, s.q.p$task == "p")
  s.q.c = query.cgm.ic2e1.u1um1 (c.c.s, m.c.s, b.c.s, u.c, um.c.s); s.q.c = subset(s.q.c, s.q.c$task == "c")
  s.q.f = query.cgm.ic2e1.u1um1 (c.f.s, m.f.s, b.f.s, u.f, um.f.s); s.q.f = subset(s.q.f, s.q.f$task == "f")
  s.q   = rbind (s.q.p, s.q.c, s.q.f); s.q$str = "s"

  q = rbind (w.q, s.q)
  rownames (q) = interaction (q$task, q$str, q$type)
  q [order (rownames(q)), ]
}

#############################################################################
# Double CC2 + Double IC2 + Underlying Mechanism Composite Model
#############################################################################
# Common parameters for tasks, separate parameters for networks.
#' @export
query.cgm.double.ic2e1.cc2e1.um  = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  ic.q = query.cgm.double.ic2e1.um (c.w, m.w, b.w, c.s, m.s, b.s, u, um); ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1.um (c.w, m.w, b.w, c.s, m.s, b.s, u, um); cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

# Common parameters for tasks, separate parameters for networks.
#' @export
query.cgm.double.ic2e1.cc2e1.um.linear  = function (c.w, m.w, b.w, c.s, m.s, b.s, u, um) {
  ic.q = query.cgm.double.ic2e1.um.linear (c.w, m.w, b.w, c.s, m.s, b.s, u, um); ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1.um.linear (c.w, m.w, b.w, c.s, m.s, b.s, u, um); cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

# Separate parameters for tasks and networks.
#' @export
query.cgm.double.ic2e1.cc2e1.um.full = function (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                                 c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s,
                                                 u.p, u.c, u.f, um.p.w, um.c.w, um.f.w, um.p.s, um.c.s, um.f.s) {
  ic.q = query.cgm.double.ic2e1.um.full (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                         c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s,
                                         u.p, u.c, u.f, um.p.w, um.c.w, um.f.w, um.p.s, um.c.s, um.f.s)
  ic.q$net = "i"
  cc.q = query.cgm.double.cc2e1.um.full (c.p.w, m.p.w, b.p.w, c.c.w, m.c.w, b.c.w, c.f.w, m.f.w, b.f.w,
                                         c.p.s, m.p.s, b.p.s, c.c.s, m.c.s, b.c.s, c.f.s, m.f.s, b.f.s,
                                         u.p, u.c, u.f, um.p.w, um.c.w, um.f.w, um.p.s, um.c.s, um.f.s)
  cc.q$net = "c"
  q = rbind (ic.q, cc.q)
  rownames (q) = interaction (q$task, q$net, q$str, q$type)
  q [order (rownames(q)), ]
}

