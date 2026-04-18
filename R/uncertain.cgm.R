#library(neldermead)
#library(optimbase)
#library (hash)

cgm.sample.size = 1000
use.uncertain.cgm.hash = FALSE

#' @export
integrate.cgm.e1.full = function (ds, e.expression, max.max.iter, TolFun, gridsize, optimizer = "fminsearch") {

  outfun = function (x, optimValues, state) {
    iter = optimValues$iteration
    if ((iter %% 10000 == 0) & iter > 0) {
      cat ("**** Iteration: ", iter, "[ Funccount: ", optimValues$funccount, ", Step: ", optimValues$procedure, "] -- ")
      cat (format (optimValues$fval, nsmall = 16), "\n", x, "\n")
    }
  }
  gridsearch = function (fun, xmin, xmax, max.grid = 100) {
    n.p = length (xmin); for (n.pts in 7:2) { gridsize = n.pts**n.p; if (gridsize < max.grid) break }
    #cat ("Actual grid size =", gridsize, "\n")
    gridlim = cbind (xmin, xmax); xgrid <- apply (gridlim, 1, function(x, ...) seq(x[1], x[2], length.out = n.pts+2)[2:(n.pts+1)], n.pts)
    xgrid = do.call (expand.grid, data.frame (xgrid))
    fgrid = apply (xgrid, 1, function(x) { do.call (fun, list (x)) })
    grid = data.frame (xgrid, f = fgrid)
    grid[order (grid$f), ]
  }
  eval.priors = function (x) {
    bad.fit = Inf
    bad.param  = function (p.val) { p.val < 0 || p.val > 1 }
    bad.params = function () { any (mapply (bad.param, x)) }
    if (bad.params ()) { bad.fit }
    else {
      ps = c (x, eval (e.expression))
      err = -sum (dbeta (ps, alpha + 1, beta + 1, log = TRUE))
      if (is.na (err)) {
        print (x); print (ps)
        sum = 0; for (i in 1:length (ds)) {
          inc = dbeta (ps [i], ds [[i]]$alpha  + 1, ds [[i]]$beta  + 1, log = TRUE); sum = sum - inc
          cat ("i=", i, "x=", ps [i],"alpha=", ds [[i]]$alpha, "beta=", ds [[i]]$beta, "inc=", inc, "sum=", sum,"\n") }
      }
      err
    }
  }
  lookup.hash = function () {
    make.key = function (sigdig) {
      key = ""; for (i in 1:length (ds)) key = paste (key, signif (ds [[i]]$m, sigdig), signif (ds [[i]]$n, sigdig), sep = "/")
      key
    }
    found = FALSE
    if (use.uncertain.cgm.hash) {
      # Make hash if this is the first call.
      if (!exists ("uncertain.cgm.hash")) {
        assign ("uncertain.cgm.hash", list (hash (), hash (), hash ()), envir = .GlobalEnv)
        assign ("uncertain.cgm.hash.hits", c (0, 0, 0), envir = .GlobalEnv)
      }
      # Make multiple keys, at different levels of precision.
      keys = c (make.key (1), make.key (2), make.key (5)); max.iters = c (1, 1, 0)
      hits = uncertain.cgm.hash.hits
      # Test each hash (from high precision to low precision) for starting x values.
      for (h in 3:1) {
        if (has.key (keys[h], uncertain.cgm.hash[[h]])) {
          entry = uncertain.cgm.hash[[h]] [[keys[h]]]
          x = entry$x; err = entry$err; max.iter = max.iters [h]; hits [h] = hits [h] + 1
          found = TRUE; break
        }
      }
    }
    else { keys = c(NA, NA, NA) }
    if (found) assign ("uncertain.cgm.hash.hits", hits, envir = .GlobalEnv)
    else {
      # Defaults to use if nothing found in hash.
      if (gridsize == 0) { x = rep(.5, num.p); err = Inf; max.iter = max.max.iter }
      else {
        # Derive starting values with grid search.
        sol = gridsearch (fun=eval.priors, xmin=rep (0, num.p), xmax=rep (1, num.p), max.grid = gridsize)
        x = unlist (sol [1, 1:num.p]); err = sol[1,"f"]; max.iter = max.max.iter
        #cat ("Best grid err =", err, "\n")
      }
    }
    list (starting.x = x, err = err, max.iter = max.iter, keys = keys)
  }

  #for (i in 1:length (ds)) { cat (i, ds [[i]]$m, ds [[i]]$alpha, ds [[i]]$beta, "\n") }
  alpha = sapply (ds, function (d) d$alpha); beta = sapply (ds, function (d) d$beta); #m = sapply (ds, function (d) d$m)
  num.p = length (ds) - 1

  # Lookup starting values in hash
  hash.entry = lookup.hash ()

  # Do the search (repeated max.iter times).
  x = hash.entry$starting.x; err = hash.entry$err; iter = 0
  if (hash.entry$max.iter > 0) {
    for (i in 1:hash.entry$max.iter) {
      if (optimizer == "fminsearch") {
        opt = optimset (OutputFcn = outfun, TolX = .0001, TolFun = TolFun, MaxIter = 1e4, MaxFunEvals = 1e5)
        sol = fminsearch (eval.priors, x, opt)
        x = neldermead.get(sol, 'xopt'); err = c (neldermead.get(sol, 'fopt'), err);
        iter = iter + sol$output$iterations; exitflag = sol$exitflag
      }
      else {
        sol = optim (x, eval.priors, control = list (trace=0, maxit=1e4), method = "Nelder-Mead")
        x = sol$par; err = c(sol$value, err); exitflag = ifelse (sol$convergence == 0, 1, 0); iter = iter + sol$counts[1]
      }
    }
  }
  if (exitflag != 1) { print (sol); print (i); fatal ("Fminsearch failure....") }

  # Store computed values in hash.
  if (use.uncertain.cgm.hash) {
    for (h in 1:3) uncertain.cgm.hash [[h]] [[hash.entry$keys[h]]] = list (x=x, err=err[1])
    #cat ("Iterations =", iter)
    #cat (", length of hash1/2/5 =", length (uncertain.cgm.hash$h1$h), length (uncertain.cgm.hash$h2$h), length (uncertain.cgm.hash$h5$h))
    #cat (", hits on hash1/2/5 =",   h1.hits,       h2.hits,       h5.hits, "\n")
    #print (hash.entry$key1)
    #print (hash.entry$key2)
    #print (hash.entry$key5)
    #print (hash.entry$starting.x)
    #print (x)
  }
  list (x = c (x, eval (e.expression)), err = err, iter = iter)
}

#' @export
integrate.cgm.e1 = function (ds, e.expression) {
  integrate.cgm.e1.full (ds, e.expression, 3, .0001, 100, optimizer = "fminsearch")$x
  #integrate.cgm.e1.full (ds, e.expression, 4, 1e-24, 100, optimizer = "optim")$x
}

#' @export
integrate.c1e1 = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[3])*(1-x[1]*x[2])))
  names (x) = c ("c", "m", "bg", "e")
  x
}

#' @export
integrate.ic2e1 = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[3])*(1-x[1]*x[2])**2))
  names (x) = c ("c", "m", "bg", "e")
  x
}

#' @export
integrate.ic2e1.full = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[5])*(1-x[1]*x[3])*(1-x[2]*x[4])))
  names (x) = c ("c1", "c2", "m1", "m2", "bg", "e")
  x
}

#' @export
integrate.ic2e1.full.no.b = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[1]*x[3])*(1-x[2]*x[4])))
  names (x) = c ("c1", "c2", "m1", "m2", "e")
  x
}

#' @export
integrate.ic3e1 = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[3])*(1-x[1]*x[2])**3))
  names (x) = c ("c", "m", "bg", "e")
  x
}

#' @export
integrate.ic3e1.full = function (ds) {
  x = integrate.cgm.e1 (ds, expression (1 -(1-x[7])*(1-x[1]*x[4])*(1-x[2]*x[5])*(1-x[3]*x[6])))
  names (x) = c ("c1", "c2", "c3", "m1", "m2", "m3", "bg", "e")
  x
}

#' @export
query.uncertain.cgm = function (d, cgm.query) {
  mvsample = mv.pdist.sample (d, cgm.sample.size) # Sample parameters.
  for (s in 1:cgm.sample.size) {
    new.q = do.call (cgm.query, as.list (mvsample [s,]))
    if (exists ("q", inherit = FALSE)) { q$y.hat = q$y.hat + new.q$y.hat } else { q = new.q }
  }
  q$y.hat = q$y.hat / cgm.sample.size
  q
}

#' @export
query.fp.uncertain.cgm = function (d, integrate.fun, cgm.query) {
  integrated.ps = do.call (integrate.fun, list (d))
  integrated.ps = integrated.ps [1:length (integrated.ps) - 1]; names (integrated.ps) = c ()
  print (integrated.ps)
  do.call (cgm.query, as.list (integrated.ps))
}

#' @export
query.uncertain.cgm.c1e1       = function (d) { query.uncertain.cgm (d, query.cgm.c1e1) }
#' @export
query.uncertain.cgm.c1e2.full  = function (d) { query.uncertain.cgm (d, query.cgm.c1e2.full) }
#' @export
query.uncertain.cgm.ic2e1.full = function (d) { query.uncertain.cgm (d, query.cgm.ic2e1.full) }
#' @export
query.uncertain.cgm.cc2e1.full = function (d) { query.uncertain.cgm (d, query.cgm.cc2e1.full) }
#' @export
query.uncertain.cgm.ch3.full   = function (d) { query.uncertain.cgm (d, query.cgm.ch3.full) }

#' @export
query.fp.uncertain.cgm.c1e1 = function (d) { query.fp.uncertain.cgm (d, integrate.c1e1, query.cgm.c1e1) }
