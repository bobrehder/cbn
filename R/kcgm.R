flip.col = function (j, cols) {
  for (c in cols) j [,c] = ifelse (j [,c] == 1, 0, 1)
  j
}

essentialize.and.merge = function (ja, jb, br = .5) {
  ja$ea = 1; ja$eb = 0
  jb$ea = 0; jb$eb = 1
  j = subset (merge.cat (ja, jb, br), p > 0)
  names (j) = colname.from.to (j, "cat", "k")
  j
}

j.w.k = function (j, j.decision) {
  row.p = function (vs) {
    decision.vars = names (j.decision) [!names (j.decision) %in% c ("k", "p")]
    vs.model = vs [decision.vars]
    p.k.f = cp (j.decision, "k", vs.model)
    j.vars.p (j, vs [joint.vs (j)]) * var.p (vs ["k"], p.k.f)
  }
  jk = merge (data.frame (k = c (0, 1)), j, by = NULL)
  jk$p = apply (jk, 1, row.p)
  subset (jk, p > 0)
}

#' @export
joint.kcgm1.d2.isolated = function (p, br = .5) {
  j = joint.skeleton (c ("k", "ea", "eb", "x", "y"))
  j$p =
    e.given.ic2 (j$x, p, 1 - p, 0, j$ea, j$eb) *
    e.given.ic2 (j$y, p, 1 - p, 0, j$ea, j$eb) *
    e.given.c (j$k, 1, 0, j$ea) *
    var.p (j$ea, br) * var.p (j$eb, 1 - br)
  j$p = ifelse (j$ea == j$eb, 0, j$p)
  normalize (subset (j, p > 0))
}

#' @export
joint.kcgm1.d2.noess = function (p, br = .5) {
  # World model.
  j = joint.kcgm1.d2.isolated (p, br)
  # User causal world model
  j.user = integrate.joint.over (j, c ("ea", "eb", "k"))
  # Decision model
  j.decision = integrate.joint.over (j, c ("ea", "eb"))
  # User causal model w labels
  j.w.k (j.user, j.decision)
}

#' @export
joint.kcgm1.d2.ess = function (p, br = .5) {
  # World model.
  j = joint.kcgm1.d2.isolated (p, br)
  # User causal world model
  j.user = integrate.joint.over (j, c ("k"))
  # Decision model
  j.decision = integrate.joint.over (j, c ("x", "y"))
  # User causal world model w labels
  j.w.k (j.user, j.decision)
}

#' @export
joint.kcgm2.d2.alt = function (c, m, p, br = .5) {
  j = joint.skeleton (c ("k", "a", "ea", "eb", "x", "y"))
  j$p =
    e.given.ic3 (j$x, p, 1 - p, m, 0, j$ea, j$eb, j$a) *
    e.given.ic2 (j$y, p, 1 - p, 0, j$ea, j$eb) *
    e.given.c (j$k, 1, 0, j$ea) *
    var.p (j$ea, br) * var.p (j$eb, 1 - br) * var.p (j$a, c)
  j$p = ifelse (j$ea == j$eb, 0, j$p)
  normalize (subset (j, p > 0))
}

#' @export
joint.kcgm2.d2.alt.ess = function (c, m, p, br = .5) {
  joint.kcgm2.d2.alt (c, m, p, br)
}

#' @export
joint.kcgm2.d2.alt.noess = function (c, m, p, br = .5) {
  j = joint.kcgm2.d2.alt (c, m, p, br)
  j$k = NULL
  # Derive decision model from isolated world model.
  j.i = joint.kcgm1.d2.isolated (p, br)
  j.decision = integrate.joint.over (j.i, c ("ea", "eb"))
  # User causal model w labels
  j.w.k (j, j.decision)
}

#' @export
joint.kcgm2.d2.um.alt.bad = function (c.alt, m.alt, m.um, p, br = .5) {
  q = 1 - p
  m.dir.a = (p - m.um * p) / (1 - m.um * p)
  m.dir.b = (q - m.um * q) / (1 - m.um * q)
  #cat (c.alt, m.alt, m.um, p, m.dir.a, m.dir.b, "\n")
  ja = joint.cgm.cc2.ac2 (m.um, p, m.dir.a, c.alt, m.alt); names (ja) = c ("uma", "ax", "ay", "x", "y", "p")
  ja$umb = 0
  print.joint.stats (ja,1)
  print (j.vars.p(ja,c(ax=1,ay=1,x=0,y=0)))
  jb = joint.cgm.cc2.ac2 (m.um, p, m.dir.b, c.alt, 0); names (jb) = c ("umb", "ax", "ay", "x", "y", "p")
  jb$uma = 0
  jb = flip.col (jb, c("x", "y"))
  essentialize.and.merge (ja, jb, br)
}

#' @export
joint.kcgm2.d2.um.alt = function (c.alt, m.alt, m.um, p, br = .5) {
  row.p = function (r) {
    e.given.icn (r["x"], c(m.dir.a, p, m.dir.b, q, m.alt), 0, c (r["ea"], r["uma"], r["eb"], r["umb"], r["ax"])) *
      e.given.icn (r["y"], c(m.dir.a, p, m.dir.b, q, m.alt), 0, c (r["ea"], r["uma"], r["eb"], r["umb"], r["ay"])) *
      e.given.c (r["uma"], m.um, 0, r["ea"]) *
      e.given.c (r["umb"], m.um, 0, r["eb"]) *
      e.given.c (r["k"], 1, 0, r["ea"]) *
      var.p (r["ea"], br) * var.p (r["eb"], 1 - br) * var.p (r["ax"], c.alt) * var.p (r["ay"], c.alt)
  }
  q = 1 - p
  m.dir.a = (p - m.um * p) / (1 - m.um * p)
  m.dir.b = (q - m.um * q) / (1 - m.um * q)
  j = joint.skeleton (c ("k", "ax", "ay", "ea", "uma", "eb", "umb", "x", "y"))
  j$p = apply (j, 1, row.p)
  normalize (subset (j, !equal.within.tol (p, 0) & ea != eb))
}

#' @export
joint.kcgm2.d2.um.alt.ess = function (c.alt, m.alt, m.um, p, br = .5) {
  joint.kcgm2.d2.um.alt (c.alt, m.alt, m.um, p, br)
}

#' @export
joint.kcgm2.d2.um.alt.noess = function (c.alt, m.alt, m.um, p, br = .5) {
  j = joint.kcgm2.d2.um.alt (c.alt, m.alt, m.um, p, br)
  j$k = NULL
  # Derive decision model from isolated world model.
  #j.d = joint.kcgm2.d2.um.alt (0, 0, m.um, p, br)
  j.d = joint.kcgm2.d2.um.alt (c.alt, m.alt, m.um, p, br)
  j.d = integrate.joint.over (j.d, c ("ea", "eb", "ax", "ay"))
  #j.d = integrate.joint.over (j.d, c ("ea", "eb"))
  # User causal model w labels
  j.w.k (j, j.d)
}

# old
joint.kcgm1.d4.w.causes = function (c, m, b, p, br) {
  j = joint.skeleton (c ("w", "x", "y", "z", "c.w", "c.x", "c.y", "c.z"))
  j$p =
    e.given.c (j$w, m, b, j$c.w) * var.p (j$c.w, c) *
    e.given.c (j$x, m, b, j$c.x) * var.p (j$c.x, c) *
    e.given.c (j$y, m, b, j$c.y) * var.p (j$c.y, c) *
    e.given.c (j$z, m, b, j$c.z) * var.p (j$c.z, c)
  j.model = integrate.joint.over (joint.cgm.c1e4 (c, p, 0), "c")
  names (j.model) = c ("w", "x", "y", "z", "p")
  j.w.k (j.model, "k")
}

joint.kcgm2.d4.w.causes = function (c, m, b, p.a, p.b) {
  j = joint.skeleton (c ("w", "x", "y", "z", "c.w", "c.x", "c.y", "c.z"))
  j$p =
    e.given.c (j$w, m, b, j$c.w) * var.p (j$c.w, c) *
    e.given.c (j$x, m, b, j$c.x) * var.p (j$c.x, c) *
    e.given.c (j$y, m, b, j$c.y) * var.p (j$c.y, c) *
    e.given.c (j$z, m, b, j$c.z) * var.p (j$c.z, c)
  j.a = integrate.joint.over (joint.cgm.c1e4 (c, p.a, 0), "c")
  j.b = integrate.joint.over (joint.cgm.c1e4 (c, p.b, 0), "c")
  names (j.a) = names (j.b) = c ("w", "x", "y", "z", "p")
  print (j.a)
  j.w.ks (j, j.a, j.b)
}

joint.kcgm.d3 = function (a.c, a.m, a.b, b.c, b.m, b.b) {
  j.cat = function (c, m, b) {
    j = joint.skeleton (c ("x", "y", "z", "m.xy", "m.yz", "m.xz"))
    print (var.p (j$xy, m["xy"]))
    j$p =
      e.given.ic1cc2cc2 (j$z, b["z"], 1, 1, 0, 1, j$x, j$m.xz, j$y, j$m.yz) *
      e.given.ic1cc2 (j$y, b["y"], 1, 0, 1, j$x, j$m.xy) *
      var.p (j$m.xy, m["xy"]) * var.p (j$m.yz, m["yz"]) * var.p (j$m.xz, m["xz"]) *
      var.p (j$x, c)
    j
  }
  j.a = j.cat (a.c, a.m, a.b); j.a$k = 1
  j.b = j.cat (b.c, b.m, b.b); j.b$k = 0
  j = rbind (j.a, j.b); j$p = j$p / 2
  j
}
