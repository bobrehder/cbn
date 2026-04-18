bin.vals = c (0, 1)

#' @export
functional.joint.skeleton = function (pcgm) {
  var.vals = setNames (lapply (pcgm$vars, \(v1) bin.vals), pcgm$vars)
  j = do.call (expand.grid, var.vals)
}

# For each state joint j, j$p reflects the probability of the exogenous variables.
# Update j$p to reflect the probability of the endogenous variables.
#' @export
functional.joint.w.endog.ps = function (j, pcgm) {
  equal.within.tol = function (x, y) {
    abs (x - y) < 1e-10
  }

  # For each system state, compute the probability of each endogenous variable. Update j$p with the result.
  # (These probabilities are all 0 or 1, as they are a deterministic function of the exogenous variables.)
  for (child.var in names (pcgm$child.var.eqs)) {
    child.var.hat = rlang::eval_tidy (pcgm$child.var.eqs[[child.var]], j)
    # Updated j$p with the probability of child.var.
    j$p = j$p * var.p (j[,child.var], child.var.hat)
  }
  # Results should already be (almost perfectly) normalized.
  if (!equal.within.tol (sum (j$p), 1))
    browser ()
  stopifnot (equal.within.tol (sum (j$p), 1))
  j$p = j$p / sum (j$p) # Make it perfectly normalized.
  canonicalized.joint (j)
}

#' @export
functional.pcgm.joint = function (pcgm) {
  j = functional.joint.skeleton (pcgm)
  # For each system state, compute the probability of each exogenous variable.
  j$p = rep (1, nrow (j))
  for (exog.var in names (pcgm$exog.ps)) {
    # For each system state, compute the probability of exog.var.
    j$p = j$p * var.p (j[,exog.var], pcgm$exog.ps[[exog.var]])
  }
  # Update the joint to reflect the probability of the endogenous variables.
  functional.joint.w.endog.ps (j, pcgm)
}

#' @export
functional.joint.from.exog.joint = function (pcgm, j.exog) {
  j.exog.vars = joint.vs (j.exog)
  stopifnot (length (pcgm$exog.vars) == length (j.exog.vars))
  stopifnot (all (pcgm$exog.vars %in% j.exog.vars))
  j = functional.joint.skeleton (pcgm)
  # Merge into the new joint the probability of each combination of the exogenous variables in j.exog.
  j = merge (j, j.exog, by=unlist (pcgm$exog.vars))
  # Update the joint to reflect the probability of the endogenous variables.
  functional.joint.w.endog.ps (j, pcgm)
}

#' @export
parameterize.func.cgm = function (fcgm, exog.ps) {
  stopifnot ('Incorrect number of exogenous probabilities encountered' = length (fcgm$exog.vars) == length (exog.ps))
  if (length (exog.ps) > 0)
    stopifnot ('Exogenous probabilities encountered with invalid names' = all (names (exog.ps) %in% fcgm$exog.vars))
  pcgm = fcgm
  pcgm$exog.ps = exog.ps[unlist (pcgm$exog.vars)]
  pcgm
}

#' @export
functional.cgm.joint = function (fcgm, exog.ps) {
  pcgm = parameterize.func.cgm (fcgm, exog.ps)
  functional.pcgm.joint (pcgm)
}

# Return the marginal probability of each endogenous variable.
#' @export
v.p.endog = function (j, pcgm) {
  setNames (v.p (j, pcgm$endog.vars), pcgm$endog.vars)
}

# Return the marginal probability of each exogenous variable.
#' @export
v.p.exog = function (j, pcgm) {
  setNames (v.p (j, pcgm$exog.vars), pcgm$exog.vars)
}

# Marginalize out endogenous variables.
#' @export
exog.joint = function (j, pcgm) {
  canonicalized.joint (joint.marginalized (j, unlist (pcgm$exog.vars)))
}

# Marginalize out exogenous variables.
#' @export
endog.joint = function (j, pcgm) {
  canonicalized.joint (joint.marginalized (j, unlist (pcgm$endog.vars)))
}

######################################
# Pre-define some commonly-used causal structures.
#   For each, also define two parameterizations: quasi-deterministics and probabilistic.
######################################

# Some default causal strengths
root.cause.p = .50
max.causal.str = .99; min.alt.str = 1 - max.causal.str
prob.causal.str = 2/3; prob.alt.str = .20

# Common multi-cause integration functions.
#' @export
noisy.or = function (C, CEu, Eu)
  (C & CEu) | Eu

#' @export
noisy.or2 = function (C1, C1Eu, C2, C2Eu, Eu)
  (C1 & C1Eu) | (C2 & C2Eu) | Eu

#' @export
noisy.or3 = function (C1, C1Eu, C2, C2Eu, C3, C3Eu, Eu)
  (C1 & C1Eu) | (C2 & C2Eu) | (C3 & C3Eu) | Eu

#' @export
noisy.and.not = function (C, CEu, Eu)
  Eu & !(C & CEu)

#' @export
elaborate.func.cgm = function (cgm) {
  cgm$exog.vars = c (cgm$exog.root.causes, cgm$exog.causal.power.vars, cgm$exog.alt.causes.vars, cgm$exog.inhib.causes.vars)
  cgm$child.vars = as.list (names (cgm$child.var.eqs))
  cgm$endog.vars = c (cgm$exog.root.causes, cgm$child.vars)
  cgm$vars = union (cgm$endog.vars, cgm$exog.vars)
  cgm
}

# Helper functions
# Assign values to a functional cgm's exogenous parameters according to their type:
#   exog.root.causes       <- c
#   exog.causal.power.vars <- m
#   exog.alt.causes.vars   <- b
#   exog.inhib.causes.vars <- i
#' @export
func.cgm.exog.ps = function (func.cgm, c, m, b, i) {
  c (
    setNames (rep (c, length (func.cgm$exog.root.causes)),       func.cgm$exog.root.causes),
    setNames (rep (m, length (func.cgm$exog.causal.power.vars)), func.cgm$exog.causal.power.vars),
    setNames (rep (b, length (func.cgm$exog.alt.causes.vars)),   func.cgm$exog.alt.causes.vars),
    setNames (rep (i, length (func.cgm$exog.inhib.causes.vars)), func.cgm$exog.inhib.causes.vars)
  )
}

# Returns a parameterized functional cgm, where the parameters are consistent
# with a quasi-deterministic causal model.
#' @export
det.func.cgm = function (func.cgm) {
  exog.ps = func.cgm.exog.ps (func.cgm, root.cause.p, max.causal.str, min.alt.str, max.causal.str)
  parameterize.func.cgm (func.cgm, exog.ps)
}

# Returns a parameterized functional cgm, where the parameters are consistent
# with a probabilistic causal model (defined by prob.causal.str and prob.alt.str).
#' @export
prob.func.cgm = function (func.cgm) {
  exog.ps = func.cgm.exog.ps (func.cgm, root.cause.p, prob.causal.str, prob.alt.str, prob.causal.str)
  parameterize.func.cgm (func.cgm, exog.ps)
}

######################################
# Functional cgms with three variables
######################################
#' @export
func.cgm.chain3 = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.causal.power.vars = list ('ABu','BCu'),
  exog.alt.causes.vars = list ('Bu','Cu'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    C=rlang::expr (noisy.or (B, BCu, Cu))
  )
))

dcgm.chain3 = det.func.cgm (func.cgm.chain3)
pcgm.chain3 = prob.func.cgm (func.cgm.chain3)

#' @export
func.cgm.chain3.inh.inh = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.inhib.causes.vars = list ('ABu','BCu'),
  exog.alt.causes.vars = list ('Bu','Cu'),
  child.var.eqs = list (
    B=rlang::expr (noisy.and.not (A, ABu, Bu)),
    C=rlang::expr (noisy.and.not (B, BCu, Cu))
  )
))

dcgm.chain3.inh.inh = det.func.cgm (func.cgm.chain3.inh.inh)
pcgm.chain3.inh.inh = prob.func.cgm (func.cgm.chain3.inh.inh)

#' @export
func.cgm.collider.ic2 = elaborate.func.cgm (list (
  exog.root.causes = list ('A','B'),
  exog.causal.power.vars = list ('ACu','BCu'),
  exog.alt.causes.vars = list ('Cu'),
  child.var.eqs = list (C=rlang::expr (noisy.or2 (A, ACu, B, BCu, Cu)))
))

dcgm.collider.ic2 = det.func.cgm (func.cgm.collider.ic2)
pcgm.collider.ic2 = prob.func.cgm (func.cgm.collider.ic2)

#' @export
func.cgm.collider.cc2 = elaborate.func.cgm (list (
  exog.root.causes = list ('A','B'),
  exog.causal.power.vars = list ('ABCu'),
  exog.alt.causes.vars = list ('Cu'),
  child.var.eqs = list (C=rlang::expr (noisy.or (A & B, ABCu, Cu)))
))

dcgm.collider.cc2 = det.func.cgm (func.cgm.collider.cc2)
pcgm.collider.cc2 = prob.func.cgm (func.cgm.collider.cc2)

######################################
# Functional cgms with four variables
######################################
#' @export
func.cgm.chain4 = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.causal.power.vars = list ('ABu','BCu','CDu'),
  exog.alt.causes.vars = list ('Bu','Cu','Du'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    C=rlang::expr (noisy.or (B, BCu, Cu)),
    D=rlang::expr (noisy.or (C, CDu, Du))
  )
))

dcgm.chain4 = det.func.cgm (func.cgm.chain4)
pcgm.chain4 = prob.func.cgm (func.cgm.chain4)

#' @export
func.cgm.chain4.bypass = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.causal.power.vars = list ('ABu','BCu','CDu','ADu'),
  exog.alt.causes.vars = list ('Bu','Cu','Du'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    C=rlang::expr (noisy.or (B, BCu, Cu)),
    D=rlang::expr (noisy.or2 (A, ADu, C, CDu, Du))
  )
))

dcgm.chain4.bypass = det.func.cgm (func.cgm.chain4.bypass)
pcgm.chain4.bypass = prob.func.cgm (func.cgm.chain4.bypass)

#' @export
func.cgm.collider.ic3 = elaborate.func.cgm (list (
  exog.root.causes = list ('A','B','C'),
  exog.causal.power.vars = list ('ADu','BDu','CDu'),
  exog.alt.causes.vars = list ('Du'),
  child.var.eqs = list (D=rlang::expr (noisy.or3 (A, ADu, B, BDu, C, CDu, Du)))
))

dcgm.collider.ic3 = det.func.cgm (func.cgm.collider.ic3)
pcgm.collider.ic3 = prob.func.cgm (func.cgm.collider.ic3)

#' @export
func.cgm.collider.cc3 = elaborate.func.cgm (list (
  exog.root.causes = list ('A','B','C'),
  exog.causal.power.vars = list ('ABCDu'),
  exog.alt.causes.vars = list ('Du'),
  child.var.eqs = list (D=rlang::expr (noisy.or (A & B & C, ABCDu, Du)))
))

dcgm.collider.cc3 = det.func.cgm (func.cgm.collider.cc3)
pcgm.collider.cc3 = prob.func.cgm (func.cgm.collider.cc3)

#' @export
func.cgm.unbal.collider = elaborate.func.cgm (list (
  exog.root.causes = list ('A','C'),
  exog.causal.power.vars = list ('ABu','BDu','CDu'),
  exog.alt.causes.vars = list ('Bu','Du'),
  #exog.inhib.causes.vars = list ('Bi','Di'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    D=rlang::expr (noisy.or2 (B, BDu, C, CDu, Du))
    #B=rlang::expr (noisy.or (A, ABu, Bu) & !Bi),
    #D=rlang::expr (noisy.or2 (B, BDu, C, CDu, Du) & !Di)
  )
))

dcgm.unbal.collider = det.func.cgm (func.cgm.unbal.collider)
pcgm.unbal.collider = prob.func.cgm (func.cgm.unbal.collider)

#' @export
func.cgm.diamond = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.causal.power.vars = list ('ABu','ACu','BDu','CDu'),
  exog.alt.causes.vars = list ('Bu','Cu','Du'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    C=rlang::expr (noisy.or (A, ACu, Cu)),
    D=rlang::expr (noisy.or2 (B, BDu, C, CDu, Du))
  )
))

dcgm.diamond = det.func.cgm (func.cgm.diamond)
pcgm.diamond = prob.func.cgm (func.cgm.diamond)

######################################
# Functional cgms with five variables
######################################
#' @export
func.cgm.extended.diamond = elaborate.func.cgm (list (
  exog.root.causes = list ('A'),
  exog.causal.power.vars = list ('ABu','BCu','BDu','CEu','DEu'),
  exog.alt.causes.vars = list ('Bu','Cu','Du','Eu'),
  child.var.eqs = list (
    B=rlang::expr (noisy.or (A, ABu, Bu)),
    C=rlang::expr (noisy.or (B, BCu, Cu)),
    D=rlang::expr (noisy.or (B, BDu, Du)),
    E=rlang::expr (noisy.or2 (C, CEu, D, DEu, Eu))
  )
))

dcgm.extended.diamond = det.func.cgm (func.cgm.extended.diamond)
pcgm.extended.diamond = prob.func.cgm (func.cgm.extended.diamond)

#' @export
func.cgm.tomato = elaborate.func.cgm (list (
  exog.root.causes = list ('A','B'),
  exog.causal.power.vars = list ('ACu','ADu','BDu','DEu'),
  exog.alt.causes.vars = list ('Cu','Du','Eu'),
  child.var.eqs = list (
    C=rlang::expr (noisy.or (A, ACu, Cu)),
    D=rlang::expr (noisy.or2 (A, ADu, B, BDu, Du)),
    E=rlang::expr (noisy.or (D, DEu, Eu))
  )
))

dcgm.unbal.tomato = det.func.cgm (func.cgm.tomato)
pcgm.unbal.tomato = prob.func.cgm (func.cgm.tomato)



