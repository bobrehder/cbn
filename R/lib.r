equal.within.tol = function (r1, r2) { abs (r1 - r2) < 1e-12 }
zero.within.tol  = function (x)      { equal.within.tol (x, 0) }
odds             = function (p)      { p / (1 - p) }   