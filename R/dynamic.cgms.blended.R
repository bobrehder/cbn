#' @export
joint.blended = function (j, alpha) {
  j = sort.joint (j)
  nvars = ncol(j) - 1
  j.bwd = j [,c (nvars:1, ncol(j))]; j.bwd = sort.joint (j.bwd)
  j$p = exp (log(j$p) + alpha * log (j.bwd$p))
  normalize (j)
}

#' @export
joint.blended.power = function (j, alpha, power) {
  j = sort.joint (j)
  nvars = ncol(j) - 1
  j.bwd = j [,c (nvars:1, ncol(j))]; j.bwd = sort.joint (j.bwd)
  #j$p = ((j$p**power + alpha*j.bwd$p**power) / (1 + alpha)) ** (1 / power)
  j$p = exp ((log(j$p) + alpha * log (j.bwd$p)) * power)
  normalize (j)
}

#############################################################################
# Blended cgms.
#############################################################################
#' @export
joint.cgm.cyc2.blended = function (c, m, b) {
  j = joint.blended (joint.c1e1 (c, m, b), 1)
  #print (joint.c1e1 (c, m, b))
  names (j) = c ("x", "y", "p")
  j
}

#' @export
joint.cgm.cyc2.blended.power = function (c, m, b, power) {
  j = joint.blended.power (joint.c1e1 (c, m, b), 1, power)
  names (j) = c ("x", "y", "p")
  j
}

#' @export
joint.cgm.cyc3.blended = function (c, m, b) {
  j.xy = joint.c1e1 (c, m, b); names (j.xy) = c ("x", "y", "p")
  j.yz = j.xy; names (j.yz) = c ("y", "z", "p")
  j.zx = j.xy; names (j.zx) = c ("z", "x", "p")
  j = data.frame ()
  for (.x in 0:1) {
    for (.y in 0:1) {
      for (.z in 0:1) {
        p = subset (j.xy, x==.x&y==.y)$p * subset (j.yz, y==.y&z==.z)$p * subset (j.zx, z==.z&x==.x)$p
        j = rbind (j, t (c (x=.x, y=.y, z=.z, p = p)))
      }
    }
  }
  normalize (j)
}

#' @export
joint.cgm.c1e1.blended = function (c, m, b, alpha) {
  joint.blended (joint.cgm.c1e1 (c, m, b), alpha)
}

#' @export
joint.cgm.c1e1.blended.power = function (c, m, b, alpha, power) {
  joint.blended.power (joint.cgm.c1e1 (c, m, b), alpha, power)
}

#' @export
joint.cgm.ch3.blended = function (c, m, b, alpha) {
  joint.blended (joint.ch3 (c, m, b), alpha)
}

#############################################################################
# Composite blended cgms.
#############################################################################
#' @export
query.cgm.cyc2.c1e1.blended = function (u, y, c, m, b, alpha) {
  j.cyc = joint.cgm.cyc2.blended (u, m, y)
  j.ce  = joint.cgm.c1e1.blended (c, m, b, alpha)
  query.cyc2.c1e1.joint (merge.independent.joints (list (j.cyc, j.ce)))
}

#' @export
query.cgm.double.cyc2.c1e1.blended = function (u.w, y.w, c.w, m.w, b.w, u.s, y.s, c.s, m.s, b.s, alpha) {
  w.q = query.cgm.cyc2.c1e1.blended (u.w, y.w, c.w, m.w, b.w, alpha); w.q$str = "w"
  s.q = query.cgm.cyc2.c1e1.blended (u.s, y.s, c.s, m.s, b.s, alpha); s.q$str = "s"
  q = rbind (w.q, s.q)
  rownames(q) = interaction (q$task, q$str, q$type)
  q
}
