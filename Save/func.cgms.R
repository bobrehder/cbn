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

####################
# Commonly used causal structures.
# Define them here, in one place.
####################

effect.var = 'E'

# Some default causal strengths
root.cause.p = .50
max.causal.str = .99; min.alt.str = 1 - max.causal.str
prob.causal.str = 2/3; prob.alt.str = .20

#' @export
elaborate.cgm.def = function (cgm) {
  cgm$endog.vars = c (cgm$root.cause.vars, cgm$child.vars)
  stopifnot (length (cgm$child.var.eqs) == length (cgm$child.vars))
  stopifnot (all (names (cgm$child.var.eqs) ==  cgm$child.vars))
  cgm$exog.vars = c (cgm$root.cause.vars, cgm$exog.strength.vars)
  cgm$vars = union (cgm$endog.vars, cgm$exog.vars)
  cgm
}

# Helper functions for deriving endogenous variables.
#' @export
ic1.fun = function (C, CEu, Eu)
  (C & CEu) | Eu

#' @export
ic2.fun = function (CA, CAEu, CB, CBEu, Eu)
  (CA & CAEu) | (CB & CBEu) | Eu

#' @export
ic3.fun = function (CA, CAEu, CB, CBEu, CC, CCEu, Eu)
  (CA & CAEu) | (CB & CBEu) | (CC & CCEu) | Eu

#################
# Three variables
#################

#################
# Common cause
#################

cgm.c1e2 = elaborate.cgm.def (list (
  root.cause.vars = list ('A'),
  child.vars = list ('B','C'),
  exog.strength.vars = list ('ABu','ACu','Bu','Cu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    C=rlang::expr (ic1.fun (A, ACu, Cu))
  )
))

pcgm.c1e2 = parameterize.func.cgm (
  cgm.c1e2,
  list (A=root.cause.p, ABu=prob.causal.str, ACu=prob.causal.str, Bu=prob.alt.str, Cu=prob.alt.str)
)

#################
# Collider with two independent causes
#################
cgm.collider.ic2 = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B'),
  child.vars = list (effect.var),
  exog.strength.vars = list ('AEu','BEu','Eu'),
  child.var.eqs = list (E=rlang::expr (ic2.fun (A, AEu, B, BEu, Eu)))
))

dcgm.collider.ic2 = parameterize.func.cgm (
  cgm.collider.ic2,
  list (A=root.cause.p, B=root.cause.p, AEu=max.causal.str, BEu=max.causal.str, Eu=min.alt.str)
)

pcgm.collider.ic2 = parameterize.func.cgm (
  cgm.collider.ic2,
  list (A=root.cause.p, B=root.cause.p, AEu=prob.causal.str, BEu=prob.causal.str, Eu=prob.alt.str)
)

#################
# Collider with two conjunctive causes
#################
cgm.collider.cc2 = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B'),
  child.vars = list (effect.var),
  exog.strength.vars = list ('ABEu','Eu'),
  child.var.eqs = list (E=rlang::expr (ic1.fun (A & B, ABEu, Eu)))
))

dcgm.collider.cc2 = parameterize.func.cgm (
  cgm.collider.cc2,
  list (A=root.cause.p, B=root.cause.p, ABEu=max.causal.str, Eu=min.alt.str)
)

pcgm.collider.cc2 = parameterize.func.cgm (
  cgm.collider.cc2,
  list (A=root.cause.p, B=root.cause.p, ABEu=prob.causal.str, Eu=prob.alt.str)
)

#################
# Collider with XOR
#################
cgm.collider.xor2 = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B'),
  child.vars = list (effect.var),
  exog.strength.vars = list ('ABEu','Eu'),
  child.var.eqs = list (E=rlang::expr (ic1.fun (xor (j$A, j$B), ABEu, Eu)))
))

dcgm.collider.xor2 = parameterize.func.cgm (
  cgm.collider.xor2,
  list (A=root.cause.p, B=root.cause.p, ABEu=max.causal.str, Eu=min.alt.str)
)

pcgm.collider.xor2 = parameterize.func.cgm (
  cgm.collider.xor2,
  list (A=root.cause.p, B=root.cause.p, ABEu=prob.causal.str, Eu=prob.alt.str)
)

#################
# Bacon, smoke, and neighbors from Lucas & Kemp (2015)
#################
cgm.bsn = elaborate.cgm.def (list (
  root.cause.vars = list ('B'),
  child.vars = list ('S','N'),
  exog.strength.vars = list ('BSu','Su','SNu','Nu'),
  child.var.eqs = list (S=rlang::expr (ic1.fun (B, BSu, Su)), N=rlang::expr (ic1.fun (S, SNu, Nu)))
))

pcgm.bsn.lk15 = parameterize.func.cgm (
  cgm.bsn,
  list (B=.9, BSu=.9, Su=min.alt.str, SNu=min.alt.str, Nu=.1)
)

#################
# Chain3 structure: A -> B -> E
#################
cgm.chain3 = elaborate.cgm.def (list (
  root.cause.vars = list ('A'),
  child.vars = list ('B',effect.var),
  exog.strength.vars = list ('ABu','Bu','BEu','Eu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    E=rlang::expr (ic1.fun (B, BEu, Eu))
  )
))

pcgm.chain3 = parameterize.func.cgm (
  cgm.chain3,
  list (A=root.cause.p, ABu=prob.causal.str, Bu=prob.alt.str, BEu=prob.causal.str, Eu=prob.alt.str)
)

#################
# Four variables
#################

#################
# Collider with three indepedent causes
#################
cgm.collider.ic3 = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B','C'),
  child.vars = list (effect.var),
  exog.strength.vars = list ('AEu','BEu','CEu','Eu'),
  child.var.eqs = list (E=rlang::expr (ic3.fun (A, AEu, B, BEu, C, CEu, Eu)))
))

dcgm.collider.ic3 = parameterize.func.cgm (
  cgm.collider.ic3,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p,
    AEu=max.causal.str, BEu=max.causal.str, CEu=max.causal.str, Eu=min.alt.str
  )
)

pcgm.collider.ic3 = parameterize.func.cgm (
  cgm.collider.ic3,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p,
    AEu=prob.causal.str, BEu=prob.causal.str, CEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Collider with conjunctive causes
#################
cgm.collider.cc3 = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B','C'),
  child.vars = list (effect.var),
  exog.strength.vars = list ('ABCEu','Eu'),
  child.var.eqs = list (E=rlang::expr (ic1.fun (A & B & C, ABCEu, Eu)))
))

dcgm.collider.cc3 = parameterize.func.cgm (
  cgm.collider.cc3,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p, ABCEu=max.causal.str, Eu=min.alt.str
  )
)

pcgm.collider.cc3 = parameterize.func.cgm (
  cgm.collider.cc3,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p, ABCEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Unbalanced collider: A -> B -> E <- C
#################
cgm.unbalanced.collider = elaborate.cgm.def (list (
  root.cause.vars = list ('A','C'),
  child.vars = list ('B',effect.var),
  exog.strength.vars = list ('ABu','Bu','BEu','CEu','Eu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    E=rlang::expr (ic2.fun (B, BEu, C, CEu, Eu))
  )
))

pcgm.unbalanced.collider = parameterize.func.cgm (
  cgm.unbalanced.collider,
  list (
    A=root.cause.p, C=root.cause.p, ABu=prob.causal.str, Bu=prob.alt.str, BEu=prob.causal.str, CEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Chain structure: A -> B -> C -> E
#################
cgm.chain4 = elaborate.cgm.def (list (
  root.cause.vars = list ('A'),
  child.vars = list ('B','C',effect.var),
  exog.strength.vars = list ('ABu','Bu','BCu','Cu','CEu','Eu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    C=rlang::expr (ic1.fun (B, BCu, Cu)),
    E=rlang::expr (ic1.fun (C, CEu, Eu))
  )
))

dcgm.chain4 = parameterize.func.cgm (
  cgm.chain4,
  list (A=root.cause.p, ABu=max.causal.str, Bu=min.alt.str, BCu=max.causal.str, Cu=min.alt.str, CEu=max.causal.str, Eu=min.alt.str)
)

pcgm.chain4 = parameterize.func.cgm (
  cgm.chain4,
  list (A=root.cause.p, ABu=prob.causal.str, Bu=prob.alt.str, BCu=prob.causal.str, Cu=prob.alt.str, CEu=prob.causal.str, Eu=prob.alt.str)
)

#################
# Chain Bypass structure: A -> B -> C -> E; A -> E
#################
cgm.chain.bypass = elaborate.cgm.def (list (
  root.cause.vars = list ('A'),
  child.vars = list ('B','C',effect.var),
  exog.strength.vars = list ('ABu','Bu','BCu','Cu','AEu','CEu','Eu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    C=rlang::expr (ic1.fun (B, BCu, Cu)),
    E=rlang::expr (ic2.fun (A, AEu, C, CEu, Eu))
  )
))

dcgm.chain4.bypass = parameterize.func.cgm (
  cgm.chain.bypass,
  list (
    A=root.cause.p, ABu=max.causal.str, Bu=min.alt.str, BCu=max.causal.str, Cu=min.alt.str,
    AEu=max.causal.str, CEu=max.causal.str, Eu=min.alt.str
  )
)

pcgm.chain4.bypass = parameterize.func.cgm (
  cgm.chain.bypass,
  list (
    A=root.cause.p, ABu=prob.causal.str, Bu=prob.alt.str, BCu=prob.causal.str, Cu=prob.alt.str,
    AEu=prob.causal.str, CEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Five variables
#################

#################
# Diamond structure: A->B C<-B->D and C->E<-D
#################
cgm.diamond = elaborate.cgm.def (list (
  root.cause.vars = list ('A'),
  child.vars = list ('B','C','D',effect.var),
  exog.strength.vars = list ('ABu','Bu','BCu','BDu','Cu','Du','CEu','DEu','Eu'),
  child.var.eqs = list (
    B=rlang::expr (ic1.fun (A, ABu, Bu)),
    C=rlang::expr (ic1.fun (B, BCu, Cu)),
    D=rlang::expr (ic1.fun (B, BDu, Du)),
    E=rlang::expr (ic2.fun (C, CEu, D, DEu, Eu))
  )
))

pcgm.diamond = parameterize.func.cgm (
  cgm.diamond,
  list (
    A=root.cause.p,
    ABu=prob.causal.str, Bu=prob.alt.str, BCu=prob.causal.str, BDu=prob.causal.str, Cu=prob.alt.str, Du=prob.alt.str,
    CEu=prob.causal.str, DEu=prob.causal.str, Eu=prob.alt.str
  )
)

pcgm.diamond.neil = parameterize.func.cgm (
  cgm.diamond,
  list (
    A=.60,
    ABu=.75, Bu=.30, BCu=.80, BDu=.50, Cu=.30, Du=.60,
    CEu=.70, DEu=.70, Eu=.20
  )
)

dcgm.diamond = parameterize.func.cgm (
  cgm.diamond,
  list (
    A=root.cause.p,
    ABu=max.causal.str, Bu=min.alt.str, BCu=max.causal.str, BDu=max.causal.str, Cu=min.alt.str, Du=min.alt.str,
    CEu=max.causal.str, DEu=max.causal.str, Eu=min.alt.str
  )
)

#################
# Tree bypass: A -> D <- B; D -> E <- C
#################
cgm.tree.bypass = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B','C'),
  child.vars = list ('D',effect.var),
  exog.strength.vars = list ('ADu','BDu','Du','DEu','CEu','Eu'),
  child.var.eqs = list (
    D=rlang::expr (ic2.fun (A, ADu, B, BDu, Du)),
    E=rlang::expr (ic2.fun (C, CEu, D, DEu, Eu))
  )
))

dcgm.tree.bypass = parameterize.func.cgm (
  cgm.tree.bypass,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p,
    ADu=max.causal.str, BDu=max.causal.str, Du=min.alt.str, DEu=max.causal.str, CEu=max.causal.str, Eu=min.alt.str
  )
)

pcgm.tree.bypass = parameterize.func.cgm (
  cgm.tree.bypass,
  list (
    A=root.cause.p, B=root.cause.p, C=root.cause.p,
    ADu=prob.causal.str, BDu=prob.causal.str, Du=prob.alt.str, DEu=prob.causal.str, CEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Rottman & Hastie: C <- A -> D <- B; D -> E
#################
cgm.tomato = elaborate.cgm.def (list (
  root.cause.vars = list ('A','B'),
  child.vars = list ('C','D','E'),
  exog.strength.vars = list ('ACu','Cu','ADu','BDu','Du','DEu','Eu'),
  child.var.eqs = list (
    C=rlang::expr (ic1.fun (A, ACu, Cu)),
    D=rlang::expr (ic2.fun (A, ADu, B, BDu, Du)),
    E=rlang::expr (ic1.fun (D, DEu, Eu))
  )
))

pcgm.tomato = parameterize.func.cgm (
  cgm.tomato,
  list (
    A=root.cause.p, B=root.cause.p,
    ACu=prob.causal.str, Cu=prob.alt.str, ADu=prob.causal.str, BDu=prob.causal.str, Du=prob.alt.str, DEu=prob.causal.str, Eu=prob.alt.str
  )
)

#################
# Seven variables
#################

#################
# Tree structure: A -> X <- B; C -> Y <- D; X -> E <- Y
#################
#cgm.tree = elaborate.cgm.def (list (
#root.cause.vars = list ('A','B','C','D'),
#child.vars = list ('X','Y',effect.var),
#exog.strength.vars = list ('AXu','BXu','Xu','CYu','DYu','Yu','XEu','YEu','Eu')
#endog.ps.fun = function (j) {
#  list (
#    X = var.p (j$X, (j$A & j$AXu) | (j$B & j$BXu) | j$Xu), # p(X|A, AXu, B, BXu, Xu)
#    Y = var.p (j$Y, (j$C & j$CYu) | (j$D & j$DYu) | j$Yu), # p(Y|C, CYu, D, DYu, Yu)
#    E = var.p (j$E, (j$X & j$XEu) | (j$Y & j$YEu) | j$Eu)  # p(E|X, XEu, Y, YEu, Eu)
#  )
#}
#))



