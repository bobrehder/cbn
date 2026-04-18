library(reshape)

equal.within.tol = function (r1, r2) { abs (r1 - r2) < 1e-12 }
zero.within.tol  = function (x)      { equal.within.tol (x, 0) }
odds             = function (p)      { p / (1 - p) }   

stderr = function (x)
  sd (x) / sqrt (length (x))

mean.deviate = function (x) 
  x - mean (x, na.rm=T)

colname.from.to = function  (d, from, to) { 
  names = colnames (d)
  names [which (names (d) == from)] = to
  names 
}

# Allows NAs, which are represented with "x".
interaction.w.nas = function (d) {
  apply (d, 1, function (r) { paste (ifelse (is.na(r), "x", r), collapse="")})
}

# Recurseively apply head to x, returning length (ns) slices of x in a list, each of size ns[i]
heads = function (x, ns) {
  xs = list (head (x, ns[1]))
  if (length (ns) > 1) 
    xs = c (xs, heads (tail (x, -ns[1]), ns[-1]))
  xs
}

standard.err = function (x, na.rm = FALSE) {
  if (is.matrix (x)) 
    apply (x, 2, se, na.rm = na.rm)
  else if (is.vector (x)) 
    sqrt (var (x, na.rm = na.rm)) / sqrt (length (x))
  else if (is.data.frame (x)) 
    sapply (x, se, na.rm = na.rm)
  else 
    sqrt (var (as.vector(x), na.rm = na.rm)) / sqrt (length (as.vector (x)))
}

dmultinom.wo.round = function (x, size = NULL, prob, log = FALSE) 
{
  K <- length(prob)
  if (length(x) != K) 
    stop("x[] and prob[] must be equal length vectors.")
  if (any(!is.finite(prob)) || any(prob < 0) || (s <- sum(prob)) == 
      0) 
    stop("probabilities must be finite, non-negative and not all 0")
  prob <- prob/s
  #x <- as.integer(x + 0.5)
  if (any(x < 0)) 
    stop("'x' must be non-negative")
  N <- sum(x)
  if (is.null(size)) 
    size <- N
  else if (size != N) 
    stop("size != sum(x), i.e. one is wrong")
  i0 <- prob == 0
  if (any(i0)) {
    if (any(x[i0] != 0)) 
      return(if (log) -Inf else 0)
    if (all(i0)) 
      return(if (log) 0 else 1)
    x <- x[!i0]
    prob <- prob[!i0]
  }
  r <- lgamma(size + 1) + sum(x * log(prob) - lgamma(x + 1))
  if (log) 
    r
  else exp(r)
}

aggregate.dvs = function (d, ivs, dvs) {  
  # Aggregate dvs. 
  m = melt (d, ivs, dvs)
  a = as.data.frame (cast (m, ...~variable, c (mean, median, length)))
  for (dv in dvs) {
    dv.mean = paste (dv, '_mean',   sep='')
    dv.len  = paste (dv, '_length', sep='')
    dv.sd   = paste (dv, '_sd', sep='')
    dv.se   = paste (dv, '_se', sep='')
    dv.95   = paste (dv, '_95', sep='')
    colnames (a) [which (colnames (a) == dv.mean)] = dv
    if (all (a[, dv.len] > 1)) {
      # Also add standard error.
      a2 = as.data.frame (cast (m, ...~variable, stats::sd))
      a[, dv.sd] = a2[, dv]
      a[, dv.se] = a2[, dv] / sqrt (a[, dv.len])
      a[, dv.95] = 1.96 * a[, dv.se]
    }
  }
  a                                
}	

pad.df.w.cols = function (df, cols) {
  for (c in cols) {
    if (!c %in% names (df))
      df[,c] = NA
  }
  df
}

vector.to.latex = function (
    x, rounds, leading='&', trailing='\\\\', sep=' & ', x.leading='', x.trailing=''
) {
  transform.x1 = function (x1, round1) {
    s = format (round (x1, round1), nsmall=round1)
    if (s=="NA") '' else paste (x.leading, s, x.trailing, sep='')
  }
  s = mapply (transform.x1, x, rounds)
  paste (leading, paste (s, collapse=sep), trailing)
}

df.cols.to.latex = function (
    df, cols, col.rounds, aggr.fun=NULL, leading='&', trailing='\\\\', 
    col.sep=' & ', col.leading='', col.trailing=''
) {
  df = pad.df.w.cols (df, cols)
  df = df[,cols]
  stopifnot (length (col.rounds) == 1 | length (col.rounds) == ncol (df))
  if (!is.null (aggr.fun))
    x = apply (df, 2, aggr.fun)
  else {
    stopifnot (nrow (df) == 1)
    x = unlist (df)
  }
  vector.to.latex (
    x, rounds=col.rounds, leading=leading, trailing=trailing, 
    sep=col.sep, x.leading=col.leading, x.trailing=col.trailing
  )
}

df.mean.stderr.to.latex = function (df, cols, col.rounds) {
  list (
    mean=df.cols.to.latex (df, cols, col.rounds, mean),
    stderr=df.cols.to.latex (df, cols, col.rounds, stderr, col.leading='(', col.trailing=')')
  )
}



