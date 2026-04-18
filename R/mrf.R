#############################################################################
# Functions for creating joint distributions for Markov random fields (MRFs).
#
# MRFs are constructed by combining their constituent factors or "clique potentials."
# Functions typically take a parameter representing the marginal probability of
# each variable in each factor plus the two-way lod (association) between those
# variables. Some routines also take the three-way association representing the
# higher order interaction of a three-variable factor.
#
# MRFs are built from the factors via two methods.
#   1. The factors are just merged (multiplied) together. This is the typical
#      method. However, in the resulting joint, the variables may not end up with
#      their specified marginal probability (because of the multiplication).
#   2. The joint is constructed in a manner that maintains the marginals while
#      retaining all the two-way and higher order interactions implied by the factors.
# The fixed.marginal parameter controls which method is used (FALSE = the 1st;
# TRUE = the 2nd).
#
# Factors have the same representation as a joint distribution but are not
# necessarily normalized.
#############################################################################
#library (neldermead)
#library (optimbase)

max.assoc = 20
#' @export
assoc.ceiling = function (assoc) {
  ifelse (abs (assoc) > max.assoc, sign(assoc) * max.assoc, assoc)
}

# Merge a list of factors.
#' @export
merge.factors = function (fs, fixed.marginals = T) {
  if (fixed.marginals) merge.factors.w.fixed.marginals (fs) else merge.joints (fs, normalize = F)
}

# Merge factors, holding the marginals constant.
# Only works for joint related by one variable. And no cycles.
#' @export
merge.factors.w.fixed.marginals = function (js) {
  expand.joint.log.linear = function (j) {
    vs = joint.vs (j); log.p = log (j$p);
    marginals =  v.p (j); marginals.1 = log (marginals); marginals.0 = log (1 - marginals)
    ls = sapply (vs, function (v) paste (".l.", v, sep = ""))
    for (i in 1:length (vs)) j[, ls[i]] = ifelse (j[,vs[i]] == 1, marginals.1 [i], marginals.0 [i])
    j [,paste ('.l.resid.', paste (vs, collapse=''), sep='')] = apply (j, 1, function (x) log (x['p']) - sum (x[ls])); j$p = NULL
    j
  }
  recurse = function (js) {
    if (length (js) == 2) {
      j.a = js[[1]]; a.names = names (j.a) [!grepl (".l.", names (j.a))]
      j.b = js[[2]]; b.names = names (j.b) [!grepl (".l.", names (j.b))]
      common = intersect (a.names, b.names)
      #cat ("*** joints being merged:\n"); print (j.a); print (j.b); print (a.names); print (b.names); print (common)
      j = merge (j.a, j.b, by = common)
      for (v in common) {
        l = paste (".l.", v, sep = ""); l.x = paste (l, ".x", sep = ""); l.y = paste (l, ".y", sep = "")
        #cat ("*** merged joints:\n"); print (j); print (l.x); print (l.y); print (j[,l.x]); print (j[,l.y])
        #stopifnot (all (equal.within.tol (j[,l.x], j[,l.y])))
        j[,l] = j[,l.x]; j[,l.x] = j[,l.y] = NULL
      }
      j
    }
    else recurse (list (js [[1]], recurse (js [2:length (js)])))
  }
  j = recurse (lapply (js, expand.joint.log.linear))
  ls = grepl (".l.", names (j))
  j$p = apply (j, 1, function (x) exp (sum (x[ls])) )
  joint.w.rownames (joint.normalized (j[,!ls]))
}

# Search space of loglinear parameters to find a joint with the given properties.
# Multiple methods and starting parameters are tried. Stops with fatal error
# if a fit better than error.tolerance is not found.
error.tolerance = .001

#' @export
optimize.w.x0 = function (caller.eval.fun, x0) {
  optimize.w.nlm = function () {
    nlm.error = function (e) {
      cat (paste ('Catching nlm error and continuing (', conditionMessage (e), ')\n', sep = ''))
      list (estimate = x0, minimum = Inf)
    }
    sol = tryCatch (nlm (caller.eval.fun, p = x0, gradtol = error.tolerance), error = nlm.error)
    list (x = sol$estimate, err = sol$minimum)
  }
  optimize.w.fminsearch = function () {
    tries = 0; iter = 0; x = x0
    opt = optimset (MaxIter = 1e4, MaxFunEvals = 1e5, TolX = error.tolerance, TolFun = error.tolerance)
    while (err > error.tolerance & tries < 3) {
      tries = tries + 1
      sol = neldermead::fminsearch (caller.eval.fun, x0 = x, opt = opt) # Then try fminsearch
      x = as.vector (t (neldermead.get(sol, 'xopt')))
      err = neldermead.get(sol, 'fopt'); iter = iter + sol$output$iterations
    }
    list (x = x, err = err, tries = tries, iter = iter)
  }
  # Nlm is faster, so try it first.
  err = Inf
  #sol = optimize.w.nlm (); err = sol$err
  if (err < error.tolerance) sol = list (x = sol$x, err = err, tries = 0, iter = 0)
  else sol = optimize.w.fminsearch ()
  sol
}

#' @export
joint.mrf.generic = function (caller.eval.fun, j.fun, df, custom.x0 = NULL) {
  eval.fun = function (x) {
    err = if (any (x < -40) | any (x > 40)) 1e100 else do.call (caller.eval.fun, list (x))
    #cat (err, x, '\n')
    err
  }
  optimize.df1 = function () {
    sol = optimise (eval.fun, interval = c(-50, 50)) #1D optimization
    list (x = sol$minimum, err = sol$objective)
  }
  optimize.dfn = function () {
    x0 = c (0, -.5, .5, -1, 1, -2, 2, -4, 4, -8, 8) # Alternative initializations
    x0 = lapply (x0, function (x0) rep (x0, df))
    if (!is.null (custom.x0)) x0 = c (list (custom.x0), x0)
    err = Inf; iter = 0; i = 1
    while (i <= length (x0) & err > error.tolerance) {
      #cat (x0[[i]], '\n')
      sol = optimize.w.x0 (eval.fun, x0[[i]])
      if (sol$err <= err) { x = sol$x; err = sol$err; init = x0[[i]] }
      iter = iter + sol$iter; i = i + 1
    }
    #cat ('*** Initializations =', i - 1, 'tries =', sol$tries, 'iters =', iter, 'best init =', init, 'best err =', err, 'best x =', x, '\n')
    list (x = x, err = err)
  }

  sol = if (df == 1) optimize.df1 () else optimize.dfn ()
  j = do.call (j.fun, list (sol$x))
  if (sol$err > error.tolerance) {
    print (j); print (v.p (j)); print (lod (j)); print (lod.3 (j))
    s = paste ('x =', paste (sol$x, collapse = ' '), ", err = ", sol$err)
    stop (paste ('joint.mrf.generic: Error tolerance exceeded after optimization:', s))
  }
  j
}

# Compute the joint of factors via sampling.
#' @export
joint.from.sampled.factors = function (fs, parent.factor = NULL, parent.vals = NULL) {
  counts = function (no.samples) {
    vis = sample (no.vars, no.samples, replace = TRUE) # Random order in which nodes are updated.
    x = unlist (jf [sample (nrow (jf), 1), vars])  # Random starting state
    counts = rep (0, nrow(jf))
    for (vi in vis) {
      x[vi] = ifelse (runif (1) < cp (jfp, vars [vi], x [-vi]), 1, 0) # Update node vi
      ji = joint.idx (jf, x); counts [ji] = counts [ji] + 1 # Note that state has been visitied.
    }
    counts
  }
  no.samples = 100000;
  jf = merge.factors (fs); vars = joint.vs (jf); no.vars = length (vars)
  jfp = jf; if (!is.null (parent.factor)) jfp = conditionalized.joint (merge.factors (c(list (parent.factor, jf))), parent.vals)
  samples = rep (round (no.samples / no.cpus), no.cpus)
  counts = apply (ldply (as.list (samples), counts, .parallel = TRUE), MARGIN = 2, sum)
  counts = counts + rep (2 ** (-no.vars), nrow (jf)) # Noninformative prior, to avoid cells with 0s.
  jf$p = counts / (no.samples + 1); stopifnot (equal.within.tol (sum (jf$p), 1))
  joint.sorted (joint.w.rownames (jf))
}

#' @export
joint.marg.err = function (marg, j) {
  err = sum (abs (v.p (j) - marg))
  if (is.nan (err)) {
    print (j)
    stop (paste ('joint.marg.err: err == is.nan: marg =', marg))
  }
  err
}

#############################################################################
# Compute a two-variable (x and y) joint given the marginal probabilty of x and y
# and the log odds ratio between them.
# (This is solved analytically, in contrast to other graphs)
#############################################################################
j.mrf.xy = joint.skeleton (c ('x','y'))

#' @export
joint.mrf.xy = function (marg.x, marg.y, assoc) {
  good.cells = function (cells) all (cells > 0 | zero.within.tol (cells))
  cells.from.a = function (a_cell) {
    b_cell = marg.x - a_cell; c_cell = marg.y - a_cell;
    c ('1.1' = a_cell, '1.0' = b_cell, '0.1' = c_cell, '0.0' = 1 - a_cell - b_cell - c_cell)
  }
  assoc = assoc.ceiling (assoc)
  theta = exp (assoc);
  if (is.na (theta) | is.nan (theta)) {
    cat (marg.x, marg.y, assoc, theta, '\n')
    stopifnot (!is.na (theta) & !is.nan (theta))
  }
  # Compute coefficients of quadratic equation.
  a = 1 - theta
  if (zero.within.tol (a))
    cells = cells.from.a (marg.x * marg.y)  # X and Y are independent
  else {
    b = 1 - marg.x - marg.y + marg.x * theta + marg.y * theta
    c = - theta * marg.x * marg.y
    sq.factor = b**2 - 4*a*c; if (sq.factor < 0) sq.factor = 0
    #cat (marg.x, marg.y, assoc, theta, a, b, c, b**2, - 4*a*c, sq.factor, '\n')
    temp = sqrt (sq.factor)
    a.root1 = (-b + temp) / (2*a); cells = cells.from.a (a.root1)
    if (!good.cells (cells)) {
      a.root2 = (-b - temp) / (2*a); cells = cells.from.a (a.root2)
      if (!good.cells (cells)) {
        cat (marg.x, marg.y, assoc, a, b, c, sq.factor, a.root1, a.root2, cells, '\n')
        browser ()
        stop ('joint.mrf.xy: Negative cells.')
      }
    }
  }
  cells = ifelse (cells >= 0, cells, 0); cells = cells / sum (cells) # Round off error might produce slightly negative cells
  j.mrf.xy$p = rev (cells)
  j.mrf.xy
}

#' @export
joint.mrf.xy.from.c1e1.params = function (c, m, b) {
  stats = cgm.c1e1.stats (c, m, b)
  joint.mrf.xy (stats$marg, stats$marg, stats$assoc)
}

#############################################################################
# GRAPHS WITH THREE VARIABLES.
#############################################################################

#############################################################################
# X=Y=Z
# A three variable chain (x, y, z). xy and yz are related; xz is not. Three-way
# is assumed to be 0.
#############################################################################
#' @export
joint.mrf.xy.yz = function (marg, assoc, fixed.marginals = TRUE) {
  f.xy = f.yz = joint.mrf.xy (marg, marg, assoc)
  names (f.xy) = c ('x','y','p'); names (f.yz) = c ('y','z','p')
  merge.factors (list (f.xy, f.yz), fixed.marginals)[c('x','y','z','p')]
}

#############################################################################
# X=Y=Z=X
# A three variable cycle (x, y, z). Assoc is the two-way (conditional) logs
# odds ratio. Three-way is assumed to be 0.
#############################################################################
mrf.xyz.names = c ('x','y','z')
j.mrf.xyz = joint.skeleton (mrf.xyz.names)

#' @export
mrf.xyz.cache = function (plen) {
  eval.p = function (r) joint.mrf.xyz.wo.cache (r$m, r$a)$p
  ms = seq (0, 1, length.out = plen); as = seq (0, max.assoc, length.out = plen)
  ps = expand.grid (m=ms, a=as)
  cat ('*** Creating mrf.xyz.cache with', nrow (ps), 'facets.\n')
  daply (ps, c('m','a'), eval.p, .parallel = F)
}

#' @export
make.and.globalize.mrf.xyz.cache = function (plen) {
  as = mrf.xyz.cache (plen)
  assign ("mrf.xyz.cache.global", list (plen = plen, as = as), envir = .GlobalEnv)
}

joint.mrf.xyz.from.cache = function (marg, assoc)  {
  i.of.p    = function (lo, hi, plen, p) ((plen - 1) * p / (hi - lo)) + 1
  i.of.p.lo = function (lo, hi, plen, p) floor (i.of.p (lo, hi, plen, p))
  i.of.p.hi = function (lo, hi, plen, p) { i = i.of.p.lo (lo, hi, plen, p); if (i < plen) i + 1 else i }
  distance = function (x.d1, x.d2, y.d1, y.d2) sqrt ((x.d1 - y.d1)**2 + (x.d2 - y.d2)**2)

  stopifnot (exists ("mrf.xyz.cache.global") & assoc >= 0)
  assoc = assoc.ceiling (assoc)
  plen = mrf.xyz.cache.global$plen
  mi.lo = i.of.p.lo (0, 1,         plen, marg);  mi.hi = i.of.p.hi (0, 1, plen, marg)
  ai.lo = i.of.p.lo (0, max.assoc, plen, assoc); ai.hi = i.of.p.hi (0, max.assoc, plen, assoc)
  #cat (marg, assoc, mi.lo, mi.hi, ai.lo, ai.hi, '\n')
  p.lo = mrf.xyz.cache.global$as[mi.lo, ai.lo, ]; p.hi = mrf.xyz.cache.global$as[mi.hi, ai.hi, ]
  # Linear interpolation.
  p.to.lo.dist  = distance (i.of.p (plen, marg), i.of.p (plen, assoc), mi.lo, ai.lo)
  hi.to.lo.dist = distance (mi.hi, ai.hi, mi.lo, ai.lo)
  w = p.to.lo.dist / hi.to.lo.dist
  j = j.mrf.xyz; j$p = w * p.hi + (1 - w) * p.lo
  if (any (is.na (j$p))) browser ()
  llw = canonical.loglinear.weights.of.joint (j)
  j = joint.mrf.xyz.fixed.marginals (marg, assoc, c (llw['x'], llw['x:y']))
  stopifnot (all (!is.na (j$p)))
  j
}

use.mrf.xyz.cache = FALSE

#' @export
joint.mrf.xyz.fixed.marginals = function (marg, assoc, custom.x0 = NULL) {
  j.fun = function (x) {
    j = j.mrf.xyz
    # 2 dfs are needed (because x, y, and z are symmetrical): one for the "main effect" and
    # one for the two-way interaction.
    j$p = exp (j$x*x[1] + j$y*x[1] + j$z*x[1] + j$x*j$y*x[2] + j$x*j$z*x[2] + j$y*j$z*x[2])
    joint.normalized (j)
  }
  eval.fun = function (x) { j = j.fun (x); joint.marg.err (marg, j) + abs (lod (j,'x','y') - assoc) }
  j = joint.mrf.generic (eval.fun, j.fun, df=2, custom.x0=custom.x0)
  j[c (mrf.xyz.names, 'p')]
}

#' @export
joint.mrf.xyz.wo.cache = function (marg, assoc, fixed.marginals = TRUE) {
  assoc = assoc.ceiling (assoc)
  if (fixed.marginals) j = joint.mrf.xyz.fixed.marginals (marg, assoc)
  else {
    f.xy = f.yz = f.zx = joint.mrf.xy (marg, marg, assoc)
    names (f.xy) = c('x','y','p'); names (f.yz) = c('y','z','p'); names (f.zx) = c('z','x','p')
    j = merge.factors (list (f.xy, f.yz, f.zx), fixed.marginals = F)
  }
  j[c (mrf.xyz.names, 'p')]
}

#' @export
joint.mrf.xyz = function (marg, assoc, fixed.marginals = TRUE) {
  if (use.mrf.xyz.cache) j = joint.mrf.xyz.from.cache (marg, assoc)
  else j = joint.mrf.xyz.wo.cache (marg, assoc)
  j[c (mrf.xyz.names, 'p')]
}

#############################################################################
# Same as joint.mrf.xyz but with a three-way.
#############################################################################
#' @export
joint.mrf.xyz.w3 = function (marg, assoc.2, assoc.3, fixed.marginals = TRUE) {
  j.fun = function (x) {
    # 3 dfs are needed: one for the "main effect", one for two-way, one for three-way.
    j$p = exp (j$x*x[1] + j$y*x[1] + j$z*x[1] + j$x*j$y*x[2] + j$x*j$z*x[2] + j$y*j$z*x[2] + j$x*j$y*j$z*x[3])
    #j$p = exp (jc$x*x[1] + jc$y*x[1] + jc$z*x[1] + jc$x*j$y*x[2] + jc$x*j$z*x[2] + jc$y*j$z*x[2] + jc$x*j$y*j$z*x[3])
    joint.normalized (j)
  }
  eval.fun = function (x) {
    j = j.fun (x);
    err = joint.marg.err (marg, j) + abs (lod (j,'x','y') - assoc.2) + abs (lod.3 (j,'x','y','z') - assoc.3)
    if (is.nan (err)) browser ()
    #print (j); print (lod (j,'x','y')); print (lod.3 (j,'x','y','z')); print (err)
    err
  }
  assoc.2 = assoc.ceiling (assoc.2); assoc.3 = assoc.ceiling (assoc.3)
  cat ('Marg =', marg, ', assoc.2 =', assoc.2, ', assoc.3 =', assoc.3, '\n')
  if (fixed.marginals) {
    j = j.mrf.xyz; jc = as.data.frame (ifelse (j == 0, -1, 1)) # Prepare for eval.fun
    j = joint.mrf.generic (eval.fun, j.fun, df = 3)
  }
  else {
    stop ('joint.mrf.xyz.w3: Not implemented.')
  }
  j[c (mrf.xyz.names, 'p')]
}

#############################################################################
# GRAPHS WITH FOUR VARIABLES.
#############################################################################

#############################################################################
# W=X=Y=Z
# A four variable chain.
#############################################################################
#' @export
joint.mrf.wx.xy.yz = function (marg, assoc, fixed.marginals = TRUE) {
  f.wx = f.xy = f.yz = joint.mrf.xy (marg, marg, assoc)
  names (f.wx) = c ('w','x','p'); names (f.xy) = c ('x','y','p'); names (f.yz) = c ('y','z','p')
  merge.factors (list (f.wx, f.xy, f.yz), fixed.marginals)[c('w','x','y','z','p')]
}

#############################################################################
# X=Y=Z=X; E=X
# A three variable cycle (x, y, z) plus e linked to x.
#############################################################################
#' @export
joint.mrf.ext.xyz = function (marg, assoc, fixed.marginals = TRUE) {
  f.ex  = joint.mrf.xy  (marg, marg, assoc); names (f.ex) = c ('e','x','p')
  f.xyz = joint.mrf.xyz (marg, assoc, fixed.marginals)
  merge.factors (list (f.ex, f.xyz), fixed.marginals)[,c('e','x','y','z','p')]
}

#############################################################################
# X=Y=Z=X; Z=E=X
# A three variable cycle (x, y, z) plus e=x=z=e, with a triple interaction.
#############################################################################
mrf.exz.xyz.names = c ('e','x','y','z')
j.mrf.exz.xyz = joint.skeleton (mrf.exz.xyz.names)

#' @export
joint.mrf.exz.xyz = function (marg, assoc.2, assoc.exz, x0 = NULL) {
  j.fun = function (x) {
    # Assuming dummy coding, assoc corresponds to the two-way interaction terms in the loglinear model.
    # 8 dfs are needed.
    j$p = exp (j$e*x[1] + j$x*x[2] + j$y*x[3] + j$z*x[4] +
                 j$e*j$x*x[5] + j$x*j$y*x[6] + j$x*j$z*x[7] + j$y*j$z*x[8] + j$e*j$x*j$z*assoc.exz)
    joint.normalized (j)
  }
  eval.fun = function (x) {
    j = j.fun (x); lods = lod (j)[c('e:x','x:z','x:y','y:z')]
    #print (x); print (j); print (lods)
    err = joint.marg.err (marg, j) + sum (abs (lods - assoc.2))
    if (is.nan (err)) {
      print (j); print (v.p (j)); print (lod (j))
      s = paste ('marg =', marg, ', assoc.2 =', assoc.2, ', assoc.exz =', assoc.exz, 'x =', paste (x, collapse = ' '))
      stop (paste ('joint.mrf.exz.xyz: err == is.nan:', s))
    }
    err
  }
  assoc.2 = assoc.ceiling (assoc.2); assoc.exz = assoc.ceiling (assoc.exz); j = j.mrf.exz.xyz
  cat ('Marg =', marg, ', assoc.2 =', assoc.2, ', assoc.exz =', assoc.exz, '\n')
  joint.mrf.generic (eval.fun, j.fun, df = 8, custom.x0 = x0)[c (mrf.exz.xyz.names, 'p')]
}

#' @export
joint.mrf.exz.xyz.from.ls = function (marg, ls.1, ls.2, ls.3) {
  j.fun = function (x) {
    # Assuming dummy coding, assoc corresponds to the two-way interaction terms in the loglinear model.
    # Only 3 dfs are needed, because y and z are symmetrical.
    #j$p = exp (j$e*x[1] + j$x*x[2] + j$y*x[3] + j$z*x[4] +
    #             j$e*j$x*x[5] + j$x*j$y*x[6] + j$x*j$z*x[7] + j$y*j$z*x[8] + j$e*j$x*j$z*ls.3)
    j$p = exp (j$e*x[1] + j$x*x[2] + j$y*x[3] + j$z*x[4] +
                 j$e*j$x*ls.2[1] + j$x*j$y*ls.2[2] + j$x*j$z*ls.2[3] + j$y*j$z*ls.2[4] + j$e*j$x*j$z*ls.3)
    joint.normalized (j)
  }
  eval.fun = function (x) {
    j = j.fun (x); lods = lod.conditional (j, x=0)[c('e:x','x:y','x:z','y:z')]
    err = joint.marg.err (marg, j) + sum (abs (lods - ls.2))
    if (is.nan (err)) {
      print (j); print (v.p (j)); print (lod (j))
      s = paste ('marg =', marg, ', assoc.exz =', assoc.exz, 'x =', paste (x, collapse = ' '))
      stop (paste ('joint.mrf.exz.xyz: err == is.nan:', s))
    }
    err
  }
  assoc.exz = assoc.ceiling (assoc.exz); j = j.mrf.ext.xyz
  joint.mrf.generic (eval.fun, j.fun, df = 4)
}

#############################################################################
# W=X=Y=Z=W
# A four variable cycle. Assoc is the two-way (conditional) logs
# odds ratio between each pair. Three-ways are assumed to be 0.
#############################################################################
mrf.wx.xy.yz.zw.names = c ('w','x','y','z')
j.mrf.wx.xy.yz.zw = joint.skeleton (mrf.wx.xy.yz.zw.names)

#' @export
joint.mrf.wx.xy.yz.zw = function (marg, assoc, fixed.marginals = T) {
  j.fun = function (x) {
    # 2 dfs are needed (because w, x, y, and z are symmetrical): one for the "main effect" and
    # one for the two-way interaction.
    j$p = exp (j$w*x[1] + j$x*x[1] + j$y*x[1] + j$z*x[1] + j$w*j$x*x[2] + j$x*j$y*x[2] + j$y*j$z*x[2] + j$z*j$w*x[2])
    joint.normalized (j)
  }
  eval.fun = function (x) { j = j.fun (x); joint.marg.err (marg, j) + abs (lod (j,'x','y') - assoc) }
  assoc = assoc.ceiling (assoc); j = j.mrf.wx.xy.yz.zw
  if (fixed.marginals) j = joint.mrf.generic (eval.fun, j.fun, df = 2)
  else {
    f.wy = f.xy = f.yz = f.zw = joint.cgm.c1e1 (c, m, b)
    names (f.wy) = c('w','x','p'); names (f.xy) = c('x','y','p')
    names (f.yz) = c('y','z','p'); names (f.zw) = c('z','w','p')
    j = merge.factors (list (f.wy, f.xy, f.yz, f.zw), fixed.marginals = F)
  }
  j[c (mrf.wx.xy.yz.zw.names, 'p')]
}

#############################################################################
# C=X; C=Y; C=Z
# A star structure in which a central variabe (c) is linked to three others (x, y, and z).
#############################################################################
mrf.cx.cy.cz.names = c ('c','x','y','z')
j.mrf.cx.cy.cz = joint.skeleton (mrf.cx.cy.cz.names)

#' @export
joint.mrf.cx.cy.cz = function (marg, assoc, fixed.marginals = TRUE) {
  j.fun = function (x) {
    # Assuming dummy coding, assoc corresponds to the two-way interaction terms in the loglinear model.
    # 3 dfs are needed because x, y, and z are symmetrical.
    j$p = exp (j$c*x[1] + j$x*x[2] + j$y*x[2] + j$z*x[2] + j$c*j$x*x[3] + j$c*j$y*x[3] + j$c*j$z*x[3])
    joint.normalized (j)
  }
  eval.fun = function (x) {
    j = j.fun (x); lods = lod (j)[c('c:x','c:y','c:z')]
    err = joint.marg.err (marg, j) + sum (abs (lods - assoc))
    if (is.nan (err)) {
      print (j); print (v.p (j)); print (lod (j))
      s = paste ('marg =', marg, ', assoc =', assoc, 'x =', paste (x, collapse = ' '))
      stop (paste ('joint.mrf.cx.cy.cz: err == is.nan:', s))
    }
    err
  }
  assoc = assoc.ceiling (assoc);
  if (fixed.marginals) {
    j = j.mrf.cx.cy.cz # Prepare for eval.fun
    j = joint.mrf.generic (eval.fun, j.fun, df = 3)
  }
  else {
    f.cx = f.cy = f.cz = joint.mrf.xy (marg, marg, assoc)
    names (f.cx) = c('c','x','p'); names (f.cy) = c('c','y','p'); names (f.cz) = c('c','z','p')
    j = merge.factors (list (f.cx, f.cy, f.cz), fixed.marginals = F)
  }
  j[c (mrf.cx.cy.cz.names, 'p')]
}


