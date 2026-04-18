#############################################################################
# Routines that convert between a joint and its loglinear parameters.
# There are different types of parameterizations:
#   Canonical (dummy codes)
#   Contrast codes (+1, -1)
#   Polynomial codes
#   Multi code (on parameter which is square of the number of "present" features.)
#############################################################################

#library (pracma)

# Given a set of predictors ("codes"), compute the loglinear weights of the joint.
loglinear.weights.of.joint = function (j, codes) {
  fm = paste ("log(p) ~", paste (colnames (codes), collapse = "+"))
  m = as.data.frame (cbind (p = j$p, codes))
  colnames (m) = c("p", colnames (codes))
  lm (as.formula (fm), m)$coefficients
}

# Compute the joint given a set of weights and codes.
joint.via.loglinear.weights = function (llw, vars, code.fun, normalize = TRUE) {
  j = joint.skeleton (vars); codes = do.call (code.fun, list (j))
  j$p = exp (codes %*% llw [2:length (llw)] + llw[1])
  if (normalize) joint.normalized (j) else j
}

#############################################################################
# Routines for canonical (dummy) codes (1 vs. 0).
############################################################################
joint.canonical.codes = function (j) {
  vars = joint.vs (j); j$dummy = rep (0, nrow (j))
  f = paste ("dummy ~ (", paste (vars, collapse = "+"), ")^", length(vars))
  codes = model.matrix (as.formula (f), j)
  codes [,2:ncol(codes)] # Drop intercept
}

canonical.loglinear.weights.of.joint = function (j) {
  loglinear.weights.of.joint (j, joint.canonical.codes (j))
}

joint.via.canonical.loglinear.weights = function (llw, normalize = TRUE) {
  # Identify variables from weights (eliminate intercept and interactions, which have ":" in them.)
  vars = names (llw) [!grepl(".*:.*", names (llw)) & names (llw) != "(Intercept)"]
  joint.via.loglinear.weights (llw, vars, joint.canonical.codes, normalize)
}

#############################################################################
# Routines for contrast codes (1 vs. -1).
############################################################################
contrast.codes = function (j) {
  vars = joint.vs (j);
  j = as.data.frame (cbind (ifelse (j [,vars] == 0, -1, 1), dummy = rep (0, nrow(j))))
  f = paste ("dummy ~ (", paste (vars, collapse = "+"), ")^", length(vars))
  codes = model.matrix (as.formula (f), j); codes = codes [,2:ncol(codes)]
  check.orthogonality (codes)
  codes
}

contrast.loglinear.weights.of.joint = function (j) {
  loglinear.weights.of.joint (j, contrast.codes (j))
}

joint.via.contrast.loglinear.weights = function (llw, normalize = TRUE) {
  # Identify variables from weights (eliminate intercept and interactions, which have ":" in them.)
  vars = names (llw) [!grepl(".*:.*", names (llw)) & names (llw) != "(Intercept)"]
  joint.via.loglinear.weights (llw, vars, contrast.codes, normalize)
}

############################################################################
# Routines for polynomial codes.
############################################################################
polynomical.codes = function (j) {
  vs = joint.vs (j)
  no.1s = apply (j[,vs], 1, sum)
  code = poly (no.1s, degree=length (vs), simple=T)
  code = cbind (code, residual.codes (code [,1]))
  colnames (code) = sapply (1:ncol(code), function (x) paste ('v', x, sep=''))
  code
}

polynomical.codes.qr = function (j) {
  vs = joint.vs (j)
  no.1s = apply (j[,vs], 1, sum)
  nx = nrow (j) - 1
  cs = sapply (1:nx, function (n) no.1s^n)
  cs = apply (cs, 2, function (x) x - mean(x))
  cs = qr.Q (qr (cs))
  check.orthogonality (cs)
  colnames (cs) = sapply (1:nx, function (x) paste ('v', x, sep=''))
  cs
}

polynomial.loglinear.weights.of.joint = function (j) {
  loglinear.weights.of.joint (j, polynomical.codes (j))
}

polynomial.loglinear.weights.of.joint.qr = function (j) {
  loglinear.weights.of.joint (j, polynomical.codes.qr (j))
}

joint.via.polynomial.loglinear.weights = function (llw, normalize = TRUE) {
  no.vars = log2 (length (llw)); stopifnot ((no.vars %% 1) == 0)
  vars = rev (rev (letters) [1:no.vars]) # Pick variables names.
  joint.via.loglinear.weights (llw, vars, polynomical.codes, normalize)
}

############################################################################
# Routines for multiplicative codes.
############################################################################
multi.code = function (j) {
  vars = joint.vs (j)
  multi.code = apply (j[,vars], 1, function (r) (sum (r)**2))
  codes = poly (multi.code, degree = length (vars))
  codes = cbind (codes, residual.codes (multi.code))
  params = list ()
  for (i in 1:ncol(codes))
    params = c (params, list (codes [,i]))
  codes = do.call (polym, params)
  colnames (codes) = c("multi", paste ("v", 2:ncol(codes), sep=""))
  check.orthogonality (codes)
  codes
}

multi.loglinear.weights.of.joint = function (j) {
  loglinear.weights.of.joint (j, multi.code (j))
}

joint.via.multiplicative.loglinear.weights = function (llw, normalize = TRUE) {
  no.vars = log2 (length (llw)); stopifnot ((no.vars %% 1) == 0)
  vars = rev (rev (letters) [1:no.vars]) # Pick variables names.
  j = joint.via.loglinear.weights (llw, vars, multi.code, normalize)
  j
}

############################################################################
# Routines for helmert codes (not fully implemented).
############################################################################
joint.helmert.codes = function (j) {
  no.1s = j$x + j$y + j$z;
  codes = contr.helmert (4)
  code.1.0   = codes [no.1s + 1, 1]
  code.2.10  = codes [no.1s + 1, 2]
  code.3.210 = codes [no.1s + 1, 3]
  f = residual.no.1s.codes ()
  code = polym (code.1.0, code.2.10, code.3.210, f$f1.a, f$f1.b, f$f2.a, f$f2.b)
  colnames (code) = c("c.1.0", "c.2.10", "c3.210", names (f))
  print (cbind (j, code.1.0, code.2.10, code.3.210, f$f1.a, f$f1.b, f$f2.a, f$f2.b))
  print (code); print (cor (code))
  code
}

helmert.loglinear.weights.of.joint = function (j) {
  j = cbind (j, joint.helmert.codes (j))
  lm (as.formula ("log(p) ~ c.1.0 + c.2.10 + c3.210 + f1.a + f1.b + f2.a + f2.b"), j)$coefficients
}

joint.via.helmert.loglinear.weights = function (llp) {
  # Skeleton of joint.
  vals = rep (list (c (0, 1)), 3); names (vals) = c ("x", "y", "z")
  j = joint.with.rownames (joint.sorted (expand.grid (vals))); j$p = 0
  #codes = polynomical.codes (j)
  # Evaluate
  j$p = exp (apply (codes, 1, function (r) { llp[1] + sum (r * llp[2:8]) } ))
  print (round (j, 3))
  joint.sorted (normalize (j))
}

############################################################################
# Utility routines.
############################################################################
check.orthogonality = function (cs) {
  pairs = combn (1:ncol(cs), 2, simplify=F)
  dots = sapply (pairs, function (pr) pracma::dot (cs[,pr[1]],cs[,pr[2]]))
  stopifnot (all (equal.within.tol (dots, 0)))
}

# Given a seed code (a vector), compute the remaining othogaonl vectors.
residual.codes = function (seed.code) {
  codes.for.level = function (idx) {
    # Generate length (idx) - 1 new codes.
    codes = contr.helmert (length (idx))
    t (apply (codes, 2, function (c) { new.code[idx] = c; new.code }))
  }
  seed.code = round (seed.code, 10)
  # Identify non-distinguished levels.
  idxs = sapply (unique (seed.code), function (l) which (seed.code == l))
  idxs = idxs[sapply (idxs, function (idx) length (idx) > 1)]
  new.code = rep (0, length (seed.code))
  # Generate new codes.
  codes = as.matrix (t (plyr::ldply (idxs, codes.for.level)))
  colnames (codes) = paste (".X.", 1:ncol (codes), sep="")
  codes
}

