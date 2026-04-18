#############################################################################
# Fluctuating cgms.
#############################################################################
#' @export
joint.fluctuating.cgm.cyc2 = function (c, m, b) {
  joint.cm..xy2 (c, m, b)
}

#' @export
joint.fluctuating.cgm.cyc2.merge = function (c, m, b, merge) {
  j = joint.cm..xy (c, m, b)
  j$p = j$p ** merge
  normalize (j)
  print (marginal(j, "x"))
  j
}

#' @export
joint.fluctuating.cgm.c1e1 = function (c, m, b, f) {
  j.c1e1 = joint.cgm.c1e1 (c, m, b); j.c1e1 = sort.joint (j.c1e1)
  j.mrf = c1e1.cgm.to.mrf (j.c1e1); names (j.mrf) = c ("c", "e", "p"); j.mrf = sort.joint (j.mrf)
  j.c1e1$p = j.c1e1$p * (1 - f) + j.mrf$p * f
  j.c1e1
}

#' @export
joint.fluctuating.cgm.c1e2 = function (c, m, b, f) {
  j.c1e2  = joint.c1e2 (c, m, b);                                                        j.c1e2     = sort.joint (sort.joint.cols (j.c1e2))
  j.cea..ceb = joint.cm.ce..xc (c, m, b); names (j.cea..ceb) = c ("ea", "c", "eb", "p"); j.cea..ceb = sort.joint (sort.joint.cols (j.cea..ceb))
  j.ceb..cea = joint.cm.ce..xc (c, m, b); names (j.ceb..cea) = c ("eb", "c", "ea", "p"); j.ceb..cea = sort.joint (sort.joint.cols (j.ceb..cea))
  j..cea.ceb = joint.cm..xy.yz (c, m, b); names (j..cea.ceb) = c ("ea", "c", "eb", "p"); j..cea.ceb = sort.joint (sort.joint.cols (j..cea.ceb))
  j.c1e2$p = (j.c1e2$p*((1-f)**2) + j.cea..ceb$p*(1-f)*f + j.ceb..cea$p*(1-f)*f + j..cea.ceb$p*(f**2))
  j.c1e2
}

#' @export
joint.fluctuating.cgm.ic2e1 = function (c, m, b, f) {
  j.ic2e1  = joint.ic2e1 (c, m, b);                                                      j.ic2e1    = sort.joint (sort.joint.cols (j.ic2e1))
  j.cae..cbe = joint.cm.ce..xe (c, m, b); names (j.cae..cbe) = c ("ca", "e", "cb", "p"); j.cae..cbe = sort.joint (sort.joint.cols (j.cae..cbe))
  j.cbe..cae = joint.cm.ce..xe (c, m, b); names (j.cbe..cae) = c ("cb", "e", "ca", "p"); j.cbe..cae = sort.joint (sort.joint.cols (j.cbe..cae))
  j..cae.cbe = joint.cm..xy.yz (c, m, b); names (j..cae.cbe) = c ("ca", "e", "cb", "p"); j..cae.cbe = sort.joint (sort.joint.cols (j..cae.cbe))
  j.ic2e1$p = (j.ic2e1$p*((1-f)**2) + j.cae..cbe$p*(1-f)*f + j.cbe..cae$p*(1-f)*f + j..cae.cbe$p*(f**2))
  j.ic2e1
}

#' @export
joint.fluctuating.cgm.cyc3 = function (c, m, b, f) {
  j.xy.yz..xz = joint.cm.xy.yz..xz (c, m, b);  names (j.xy.yz..xz) = c ("x", "y", "z", "p"); j.xy.yz..xz = sort.joint (sort.joint.cols (j.xy.yz..xz))
  j.yz.zx..xy = joint.cm.xy.yz..xz (c, m, b);  names (j.yz.zx..xy) = c ("y", "z", "x", "p"); j.yz.zx..xy = sort.joint (sort.joint.cols (j.yz.zx..xy))
  j.zx.xy..yz = joint.cm.xy.yz..xz (c, m, b);  names (j.zx.xy..yz) = c ("z", "x", "y", "p"); j.zx.xy..yz = sort.joint (sort.joint.cols (j.zx.xy..yz))
  j.xy..yz.xz = joint.cm.xy..yz.xz (c, m, b);  names (j.xy..yz.xz) = c ("x", "y", "z", "p"); j.xy..yz.xz = sort.joint (sort.joint.cols (j.xy..yz.xz))
  j.yz..zx.xy = joint.cm.xy..yz.xz (c, m, b);  names (j.yz..zx.xy) = c ("y", "z", "x", "p"); j.yz..zx.xy = sort.joint (sort.joint.cols (j.yz..zx.xy))
  j.zx..xy.yz = joint.cm.xy..yz.xz (c, m, b);  names (j.zx..xy.yz) = c ("z", "x", "y", "p"); j.zx..xy.yz = sort.joint (sort.joint.cols (j.zx..xy.yz))
  j..xy.yz.xz = joint.cm..xy.yz.xz (c, m, b);  names (j..xy.yz.xz) = c ("x", "y", "z", "p"); j..xy.yz.xz = sort.joint (sort.joint.cols (j..xy.yz.xz))
  j = j.xy.yz..xz
  j$p =
    j.xy.yz..xz$p*(1-f)**2*f + j.yz.zx..xy$p*(1-f)**2*f + j.zx.xy..yz$p*(1-f)**2*f +
    j.xy..yz.xz$p*(1-f)*f**2 + j.yz..zx.xy$p*(1-f)*f**2 + j.zx..xy.yz$p*(1-f)*f**2 + j..xy.yz.xz$p*f**3
  normalize (j)
}

#############################################################################
# Composite fluctuating cgms.
#############################################################################
#' @export
joint.fluctuating.cgm.cyc2.c1e1 = function (u, y, c, m, b, f) {
  j.cyc = joint.fluctuating.cgm.cyc2 (u, m, y)
  j.ce  = joint.fluctuating.cgm.c1e1 (c, m, b, f)
  merge.independent.joints (list (j.cyc, j.ce))
}
#' @export
query.cgm.cyc2.c1e1.fluctuating = function (u, y, c, m, b, f) {
  query.cyc2.c1e1.joint (joint.fluctuating.cgm.cyc2.c1e1 (u, y, c, m, b, f))
}

#' @export
joint.fluctuating.cgm.cyc2.c1e1.merge = function (u, y, c, m, b, f) {
  j.cyc = joint.fluctuating.cgm.cyc2.merge (u, m, y, merge)
  j.ce  = joint.fluctuating.cgm.c1e1 (c, m, b, f)
  merge.independent.joints (list (j.cyc, j.ce))
}
#' @export
query.cgm.cyc2.c1e1.fluctuating.merge = function (u, y, c, m, b, f) {
  query.cyc2.c1e1.joint (joint.fluctuating.cgm.cyc2.c1e1.merge (u, y, c, m, b, f))
}

#' @export
query.cgm.double.cyc2.c1e1.fluctuating = function (u.w, y.w, c.w, m.w, b.w, u.s, y.s, c.s, m.s, b.s, f) {
  w.q = query.cgm.cyc2.c1e1.fluctuating (u.w, y.w, c.w, m.w, b.w, f); w.q$str = "w"
  s.q = query.cgm.cyc2.c1e1.fluctuating (u.s, y.s, c.s, m.s, b.s, f); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames(q) = interaction (q$task, q$str, q$type)
  q
}

#' @export
query.cgm.double.cyc2.c1e1.fluctuating.merge = function (u.w, y.w, c.w, m.w, b.w, u.s, y.s, c.s, m.s, b.s, merge, f) {
  w.q = query.cgm.cyc2.c1e1.fluctuating.merge (u.w, y.w, c.w, m.w, b.w, f); w.q$str = "w"
  s.q = query.cgm.cyc2.c1e1.fluctuating.merge (u.s, y.s, c.s, m.s, b.s, f); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames(q) = interaction (q$task, q$str, q$type)
  q
}

