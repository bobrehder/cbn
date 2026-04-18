# Uncertainty represented as one or more alternative joints.

#' @export
cp.over.alternatives = function (alt.hs, v, state) {
  weighted.cp = function (p, j) { p * cp (j, v, state) }
  sum (mapply (weighted.cp, alt.hs$ps, alt.hs$js))
}

#' @export
alternatives.from.links = function (vars, links, ps, bs) {
  alt.grid = expand.grid (rep (list (c (0, 1)), length (links)))

  stopifnot (length (links) == length (ps))
  stopifnot (length (vars) == length (bs))
  no.vars = length (vars)
  alt.hs = list (js = c(), ps = c())
  for (h in 1:nrow (alt.grid)) {
    ms = matrix (rep (0, no.vars**2), no.vars, no.vars, dimnames = list (vars, vars))
    for (l in 1:length(links)) { ms [links[[l]]$from, links[[l]]$to] = links[[l]]$m * alt.grid [h, l]}
    j = generatitve.joint.generic (ms, bs)
    alt.hs$js = c (alt.hs$js, list(j))
    p = prod (mapply (function (l, p) ifelse (l == 1, p, 1 - p), alt.grid [h,], ps))
    alt.hs$ps = c (alt.hs$ps, p)
  }
  alt.hs
}
