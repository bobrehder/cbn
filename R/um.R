#' @export
joint.um = function (j, ph, q=.5) {
  if (q == .5)
    ps.other = 1 / nrow (j)
  else {
    vs = joint.vs (j)
    ps.other = apply (j, 1, \(j1) {
      prod (sapply (j1[vs], \(v1) {
        if (v1==1) q else 1 - q
      }))
    })
  }
  j$p = ph * j$p + (1 - ph) * ps.other
  stopifnot (equal.within.tol (sum (j$p), 1))
  j$p = j$p / sum (j$p)
  stopifnot (all (j$p > 0))
  j
}

