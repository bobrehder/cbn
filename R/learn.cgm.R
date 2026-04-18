#' @export
cgm.data.loglk = function (j.fun, cgm.params, data, w.nas = F) {
  j = do.call (j.fun, cgm.params)
  if (w.nas) sequence.loglk (j, data, w.nas = T)
  else sample.loglk (j, data)
}

#' @export
cgm.visible.data.loglk = function (j.fun, cgm.params, visible.vars, data)
  log (cgm.visible.data.likelihood (j.fun, cgm.params, visible.vars, data))

#' @export
most.likely.cgm.params = function (j.fun, data, p.range=default.param.range, with.nas=F, verbose=F) {
  param.specs = param.specs.from.ranges (names (formals (j.fun)), p.range)
  param.specs = lapply (param.specs, function (ps) { ps$logit = all (ps$range == default.param.range); ps })
  err.fun = function (x) {
    err = -cgm.data.loglk (j.fun, as.list (x), data, with.nas)
    if (is.na (err)) { print (err); print (x); stopifnot (!is.na (err)) }
    err
  }
  model.fit (err.fun, param.specs, verbose=verbose)$params
}

#' @export
update.cgm.params = function (d, true.params, sample.size) {
  for (p in length (d)) { update.beta.pdist (d [[p]], true.params [p], sample.size) }
  d
}

#' @export
learn.link.in.cgm = function (cgm.joint.fun, true.params, link.to.learn, sample.size) {
  j = do.call (cgm.joint.fun, as.list (true.params))
  s = sample.joint (j, sample.size);
  visible.s = occluded.sample (s, link.to.learn)
  colnames (visible.s) = c ("c", "e", "count")
  ps = most.likely.cgm.params (joint.cgm.c1e1, visible.s); colnames (ps) = c ("c", "m", "b")
  ps
}

#' @export
learn.ic2e1.in.cgm = function (cgm.joint.fun, true.params, ic2e1.vars, sample.size) {
  j = do.call (cgm.joint.fun, as.list (true.params))
  s = sample.joint (j, sample.size);
  visible.s = integrate.sample.over.others (s, ic2e1.vars)
  colnames (visible.s) = c ("ca", "cb", "e", "count")
  most.likely.cgm.params (joint.cgm.ic2e1.full, visible.s); colnames (ps) = c ("ca", "cb", "ma", "mb", "b")
}

#' @export
learn.link.in.uncertain.cgm = function (d, cgm.joint.fun, link.to.learn, cgm.sample.size, data.sample.size) {
  process.sample = function (s) { learn.link.in.cgm (cgm.joint.fun, as.list (s), link.to.learn, data.sample.size) }
  mvsample = mv.pdist.sample (d, cgm.sample.size) # Sample parameters from distribution(s) in d.
  learned.ps = aaply (mvsample, 1, process.sample, .parallel = TRUE)
  mean (as.data.frame (learned.ps)); names (mean.ps) = c ("c", "m", "b")
}

#' @export
learn.ic2e1.in.uncertain.cgm = function (d, cgm.joint.fun, link.to.learn, cgm.sample.size, data.sample.size) {
  process.sample = function (s) { learn.ic2e1.in.cgm (cgm.joint.fun, as.list (s), link.to.learn, data.sample.size) }
  mvsample = mv.pdist.sample (d, cgm.sample.size) # Sample parameters from distribution(s) in d.
  learned.ps = aaply (mvsample, 1, process.sample, .parallel = TRUE)
  mean.ps = mean (as.data.frame (learned.ps)); names (mean.ps) = c ("ica", "icb", "ma", "mb", "b")
  mean.ps
}

