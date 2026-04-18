###############################
# Applies the ESM's (Extended Structural Model) stability paramter to an "actual" joint.
###############################
#' @export
esm.alts.internal = function (pcgm, j.actual, stability) {
  weighted.ps = function (psA, psB, wt) {
    psA * wt + psB * (1 - wt)
  }

  # Extract posterior probabilisties on all exogenous variables in light of observation (actual.state).
  exog.vars = names (pcgm$exog.ps)
  exog.posteriors = v.p (j.actual, exog.vars)[exog.vars]
  # Given stability parameter, compute weighted average of prior and posterior exogenous probabilities.
  wtd.exog.ps = weighted.ps (exog.posteriors, unlist (pcgm$exog.ps), stability)
  # Compute the resulting joint.
  j.esm = functional.cgm.joint (pcgm, as.list (wtd.exog.ps))
  # Marginalize out the exogenous variables.
  endog.joint (j.esm, pcgm)
}

# Runs the ESM (Extended Structural Model) against a causal structure, an actual state.
# and a stability parameter.
# An "alternative possible worlds" joint over the endogenous variables is returned.
#' @export
esm.alternatives.via.joint = function (pcgm, j.sys, actual.state, stability) {
  # Update joint on the basis of what was actually observed.
  j.actual = joint.conditionalized (j.sys, actual.state)
  # Apply each stability parameter value.
  esm.alts.internal (pcgm, j.actual, stability)
}

# Runs the ESM (Extended Structural Model) against a causal structure, an actual state,
# and a stability parameter.
# (Same as esm.alternatives.via.joint except it doesn't assume that j.sys has been computed.)
#' @export
esm.alternatives = function (pcgm, actual.state, stability) {
  # Compute the system's joint distribution.
  j.sys = functional.pcgm.joint (pcgm)
  esm.alternatives.via.joint (pcgm, j.sys, actual.state, stability)
}

# Same as esm.alternatives, but returns one joint for each stability parameter.
# (This is faster then calling esm.alternatives repeatedly.)
#' @export
multi.esm.alternatives = function (pcgm, actual.state, stabilities) {
  # Compute the system's joint distribution.
  j.sys = functional.pcgm.joint (pcgm)
  # Update joint on the basis of what was actually observed.
  j.actual = joint.conditionalized (j.sys, actual.state)
  # Apply each stability parameter value.
  js = plyr::llply (stabilities, \(st1) {
    esm.alts.internal (pcgm, j.actual, st1)
  })
  names (js) = stabilities
  js
}

###############################
# Apply the EXS (the Exogenous Sampler) to an "actual" joint.
###############################
#' @export
exs.alts.internal = function (pcgm, j.sys, j.actual, lambda, use.neighbors=T, method='mutate') {
  # Compute (system and actual) joint on just exogenous variables (i.e., exclude endogoenous).
  j.exog.sys = exog.joint (j.sys, pcgm)
  j.exog.actual = exog.joint (j.actual, pcgm)
  stopifnot (all (rownames (j.exog.sys) == rownames (j.exog.actual)))
  neighbors = if (use.neighbors) neighbors.of.j (j.exog.sys) else NULL
  # Carry out MCMC sampling on the exogenous variables starting at their actual state.
  j.sampled.exog = joint.ms.exact (j.exog.sys, lambda, bias=T, neighbors=neighbors, prototype=j.exog.actual, method=method)
  # Compute full joint (exogenous and endogenous vars) on the basis of the sampled exogenous variables.
  j.sampled.full = functional.cgm.joint (pcgm, v.p (j.sampled.exog, names (pcgm$exog.ps)))
  # Just the endogenous
  endog.joint (j.sampled.full, pcgm)
}

# Runs EXS against a causal structure, an actual state, and a chain length (lambda).
# An "alternative possible worlds" joint over the endogenous variables is returned.
#' @export
exs.alternatives.via.joint = function (pcgm, j.sys, actual.state, lambda, use.neighbors=T, method='mutate') {
  # Update joint on the basis of what was actually observed. The will perform inference on the exogenous variables.
  j.actual = joint.conditionalized (j.sys, actual.state)
  exs.alts.internal (pcgm, j.sys, j.actual, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as exs.alternatives.via.joint except it doesn't assume that j.sys has been computed.
#' @export
exs.alternatives = function (pcgm, exog.ps, actual.state, lambda, use.neighbors=T, method='mutate') {
  # Compute the joint for the "system."
  j.sys = functional.pcgm.joint (pcgm)
  exs.alternatives.via.joint (pcgm, j.sys, actual.state, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as exs.alternatives, but returns one joint for each lambda parameter.
# (This is faster then calling exs.alternatives repeatedly.)
#' @export
multi.exs.alternatives = function (pcgm, actual.state, lambdas, use.neighbors=T, method='mutate') {
  # Compute the joint for the "system."
  j.sys = functional.pcgm.joint (pcgm)
  # Update joint on the basis of what was actually observed.
  j.actual = joint.conditionalized (j.sys, actual.state)
  # Apply each value of lambda
  js = plyr::llply (lambdas, \(lambda) {
    exs.alts.internal (pcgm, j.sys, j.actual, lambda, use.neighbors=use.neighbors, method=method)
  }, .parallel=lambdas.in.parallel)
  names (js) = lambdas
  js
}

###############################
# Applies the EXSC (the "correlated" version of the EXS) to an "actual" joint.
###############################
#' @export
exs.corr.alts.internal = function (pcgm, j.sys, j.actual, lambda, use.neighbors=T, method='mutate') {
  # Compute (system and actual) joint on just exogenous variables (i.e., exclude endogoenous).
  j.exog.sys = exog.joint (j.sys, pcgm)
  j.exog.actual = exog.joint (j.actual, pcgm)
  stopifnot (all (rownames (j.exog.sys) == rownames (j.exog.actual)))
  neighbors = if (use.neighbors) neighbors.of.j (j.exog.sys) else NULL
  j.sampled.exog = joint.ms.exact (j.exog.sys, lambda, bias=T, neighbors=neighbors, prototype=j.exog.actual, method=method)
  # Compute full joint (exogenous and endogenous vars) on the basis of the sampled exogenous variables.
  j.sampled.full = functional.joint.from.exog.joint (pcgm, j.sampled.exog)
  # Just the endogenous
  endog.joint (j.sampled.full, pcgm)
}

# Runs EXS against a causal structure an actual state, and a chain length (lambda).
# An "alternative possible worlds" joint over the endogenous variables is returned.
#' @export
exs.corr.alternatives.via.joint = function (pcgm, j.sys, actual.state, lambda, use.neighbors=T, method='mutate') {
  # Update joint on the basis of what was actually observed. The will perform inference on the exogenous variables.
  j.actual = joint.conditionalized (j.sys, actual.state)
  exs.corr.alts.internal (pcgm, j.sys, j.actual, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as exs.alternatives.via.joint except it doesn't assume that j.sys has been computed.
#' @export
exs.corr.alternatives = function (pcgm, exog.ps, actual.state, lambda, use.neighbors=T, method='mutate') {
  # Compute the joint for the "system."
  j.sys = functional.pcgm.joint (pcgm)
  exs.corr.alternatives.via.joint (pcgm, j.sys, actual.state, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as exs.corr.alternatives, but returns one joint for each lambda parameter.
# (This is faster then calling exs.corr.alternatives repeatedly.)
#' @export
multi.exs.corr.alternatives = function (pcgm, actual.state, lambdas, use.neighbors=T, method='mutate') {
  # Compute the joint for the "system."
  j.sys = functional.pcgm.joint (pcgm)
  # Update joint on the basis of what was actually observed.
  j.actual = joint.conditionalized (j.sys, actual.state)
  # Apply each value of lambda
  js = plyr::llply (lambdas, \(lambda) {
    exs.corr.alts.internal (pcgm, j.sys, j.actual, lambda, use.neighbors=use.neighbors, method=method)
  }, .parallel=lambdas.in.parallel)
  names (js) = lambdas
  js
}

###############################
# Applies the MS to an "actual" state
###############################
#' @export
ms.alternatives.via.endog.joint = function (j.sys.endog, actual.state, lambda, use.neighbors, method='mutate') {
  # Compute MS's prototype on the basis of what actually happended.
  joint.vars = joint.vs (j.sys.endog)
  stopifnot (length (actual.state) == length (joint.vars) & all (names (actual.state) %in% joint.vars))
  prototype = paste (actual.state, collapse='')
  neighbors = if (use.neighbors) neighbors.of.j (j.sys.endog) else NULL
  joint.ms.exact (j.sys.endog, lambda, neighbors=neighbors, prototypes=prototype)
}

# Runs MS against a causal structure, an actual state, and a chain length (lambda).
# An "alternative possible worlds" joint over the endogenous variables is returned.
#' @export
ms.alternatives.via.joint = function (pcgm, j.sys, actual.state, lambda, use.neighbors, method='mutate') {
  j.sys = functional.pcgm.joint (pcgm)
  # Collapse structural causal model into a normal probabilistic model.
  j.sys.endog = canonicalized.joint (joint.marginalized (j.sys, vs=unlist (pcgm$endog.vars)))
  ms.alternatives.via.endog.joint (j.sys.endog, actual.state, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as ms.alternatives.via.joint except it doesn't assume that j.sys has been computed.
#' @export
ms.alternatives = function (pcgm, actual.state, lambda, use.neighbors, method='mutate') {
  j.sys = functional.pcgm.joint (pcgm)
  ms.alternatives.via.joint (pcgm, j.sys, actual.state, lambda, use.neighbors=use.neighbors, method=method)
}

# Same as ms.alternatives, but returns one joint for each lambda parameter.
# (This is faster then calling ms.alternatives repeatedly.)
#' @export
multi.ms.alternatives = function (pcgm, actual.state, lambdas, use.neighbors, method='mutate') {
  j.sys = functional.pcgm.joint (pcgm)
  # Collapse structured causal model into a normal probabilistic model.
  j.sys.endog = canonicalized.joint (joint.marginalized (j.sys, vs=unlist (pcgm$endog.vars)))
  # Apply each value of lambda
  js = plyr::llply (lambdas, \(lambda) {
    ms.alternatives.via.endog.joint (j.sys.endog, actual.state, lambda, use.neighbors=use.neighbors, method=method)
  }, .parallel=lambdas.in.parallel)
  names (js) = lambdas
  js
}

# In alternative world j.alts, compute the correlation (phi) between each (actual) cause and the (actual) effect.
#' @export
causal.selections = function (j.alts, actual.causes, actual.effect, mismatch.as.0=T, tau=1) {
  flip.var = function (actual.var) {
    if (!actual.var) {
      j.alts[,names (actual.var)] = ifelse (j.alts[,names (actual.var)], 0, 1)
    }
    j.alts
  }

  stopifnot (length (actual.effect) == 1)
  # Compute phi between each actual cause and the actualeffect
  j.alts = flip.var (actual.effect)
  measures = lapply (names (actual.causes), \(c1) {
    j.alts = flip.var (actual.causes[c1])
    phi = cbn::phi (j.alts, c1, names (actual.effect))
    lod = cbn::lod (j.alts, c1, names (actual.effect))
    list (phi=phi, lod=lod)
  })
  cors = setNames (sapply (measures, \(c1) c1$phi), names (actual.causes))
  lods = setNames (sapply (measures, \(c1) c1$lod), names (actual.causes))

  # Also compute softmax and sigmoid for each measure
  cors.sftmx = exp (cors / tau) / sum (exp (cors / tau))
  cors.sigmoid = 1 / (1 + exp (-cors))
  lods.sftmx = exp (lods / tau) / sum (exp (lods / tau))
  lods.sigmoid = 1 / (1 + exp (-lods))

  # Special handling for the case where the cause's state is different from the effect's.
  # If parameter mismatch.as.0 = T, the predictions for such causes are set to 0.
  ce.mismatch = actual.causes != actual.effect
  if (any (ce.mismatch) & mismatch.as.0) {
    #cat ('Warning: Mismatching causes:', names (actual.causes)[ce.mismatch], '\n')
    cors[ce.mismatch] = cors.sftmx[ce.mismatch] = cors.sigmoid[ce.mismatch] =
      lods[ce.mismatch] = lods.sftmx[ce.mismatch] = 0
  }

  pred.df = data.frame (
    cause=names (actual.causes),
    cors=cors, sftmx=cors.sftmx, sigmoid=cors.sigmoid, ce.mismatch=ce.mismatch,
    lod=lods, lod.sftmx=lods.sftmx, lod.sigmoid=lods.sigmoid
  )
}


# In alternative world j.alts, compute the correlation (phi) between each (actual) cause and the (actual) effect.
#' @export
counterfactual.conditionals = function (j.alts, gx=NULL) {
  # Return the probability of each variable conditioned on gx.
  if (!is.null (gx))
    j.alts = joint.conditionalized (j.alts, gx)
  var.ps = v.p (j.alts)
  data.frame (var=names (var.ps), prob=var.ps)
}




