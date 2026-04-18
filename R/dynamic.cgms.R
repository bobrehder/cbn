#############################################################################
# Routines that return joint distributions for dynamic Bayes nets (DBNs), ones
# with causal cycles that unfold over time.
#############################################################################
#library (plyr)

unfold.in.parallel = F

# Utility function for the computing joint for the final layer of a dynamic cgm.
# j is the joint at time 0. Transition.j computes the joint at time step n given variables states at n - 1.
# Returns the joint after then transition is applied n times, n = steps.
#' @export
joint.dynamic = function (j, transition.fun, steps = Inf, keep.history = FALSE) {

  # Returns square matrix of transition probabilities.
  # Each row is the joint that obtains for that setting of the parents.
  transition.table = function () {
    transition.ps = function (x) { do.call (transition.fun, c (list (j), as.list (x))) }
    plyr::aaply (as.matrix (j [,joint.vs (j)]), .margins = 1, transition.ps, .parallel = unfold.in.parallel)
  }

  joint.final = function () {
    tt = transition.table ()
    # Compute joint at each time step.
    s = 0; p.change = 0; max.steps = min (ceiling (steps), 1000)
    while ((s < max.steps) & (p.change < .9999999999)) {
      s = s + 1
      last.p = j$p
      j$p = t (t(j$p) %*% tt)  # Matrix multiplication at each time step.
      if (steps == Inf) {
        stop ('joint.dynamic: Not implemented')
        # This line of code won't work: cos is a one parameter function.
        # p.change = cos (last.p, j$p)
      }
      if (s >= max.steps) {
        # Last iteration, check to see if steps is a fraction (which means we must computer weighted average of last two steps).
        if ((steps != Inf) & (steps %% 1 > 0))
          j$p = last.p * (1 - steps %% 1) + j$p * steps %% 1
      }
      #cat ('*** Current step =', s, 'cosine', p.change, '\n'); print (p.change, digits = 20); #print (j)
    }
    joint.sorted (joint.w.rownames (j))
  }

  joint.exploded = function () {
    j = joint.sorted (j); ps = j$p; tt = as.vector (t (transition.table ()))
    for (s in 1:steps) {
      # Replicate each element of ps a number of times equal to the number of distinct states in j.
      ps = as.vector (sapply (ps, function (p) rep (p, nrow (j))))
      # Each slice of pp gets multiplied by transition table (tt gets recycled when s > 1)
      ps = as.vector (tt * ps)
      stopifnot (equal.within.tol (sum(ps), 1))
    }
    # Each variable name is indexed by time.
    j = joint.skeleton (sapply (0:steps, function (s) paste (joint.vs (j), s, sep="."))); j$p = ps
    subset (j, p != 0)
  }

  if (keep.history) { joint.exploded () } else { joint.final () }
}


# Same as joint.dynamic, except initial joint is expressed of indepedenent variable probabilities.
#' @export
joint.dynamic.by.pt = function (initial.pt, transition.j, steps = Inf, keep.history = FALSE) {
  joint.dynamic (independent.joint (initial.pt), transition.j, steps, keep.history)
}

#############################################################################
# Generic network: Any number of variables, connected in arbitrary (generative) ways.
# m is a square matrix of connection strengths (rows = from; columns = to)
# Variables are independent at time 0, each appearing with probability u.
#############################################################################
#' @export
joint.dynamic.generic.driver = function (j, ms, b, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, ...) {
    var.p  = function (v, i) e.given.icn (v, ms[,i], b, list (...))
    var.ps = function (e)    prod (mapply (var.p, e [1:no.vars], 1:no.vars))
    apply (j, MARGIN = 1, var.ps) # The probability of each variable combination at time t, given parents at t-1
  }
  no.vars = ncol (ms)
  stopifnot (nrow (ms) == no.vars, no.vars == length (joint.vs (j))) # Must be square and consistent with initial j.
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.dynamic.generic = function (u = .5, ms, b, steps = Inf, keep.history = FALSE) {
  joint.dynamic.generic.driver (independent.joint (rep (u, ncol (ms))), ms, b, steps, keep.history)
}

#############################################################################
# Two feature cycle.
#############################################################################
cgm.cyc2.names = c ('x','y')
j.cgm.cyc2 = joint.skeleton (cgm.cyc2.names)

#' @export
joint.cgm.cyc2.driver = function (j, m, i, y, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, x0, y0) {
    e.given.ic2 (j$x, i, m, y, x0, y0) * e.given.ic2 (j$y, i, m, y, y0, x0)
  }
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.cgm.cyc2 = function (u = .5, i, m, y, steps = Inf, keep.history = FALSE) {
  j = independent.joint (setNames (c (u, u), cgm.cyc2.names))
  joint.cgm.cyc2.driver (j, m, i, y, steps, keep.history)
}

# Same as joint.cgm.cyc2, but initial joint derived from a chain model.
#' @export
joint.cgm.cyc2.correlated = function (c, m, b, y, steps = Inf) {
  joint.cgm.cyc2.driver (joint.cm..xy (c, m, b), m, 1, y, steps)
}

q.cgm.cyc2 = joint.query.skeleton (j.cgm.cyc2, max.conditioners = 0)
#' @export
query.cgm.cyc2.joint      = function (j) joint.query.driver (j, q.cgm.cyc2)
#' @export
query.cgm.cyc2            = function (u, i, m, b, steps) query.cgm.cyc2.joint (joint.cgm.cyc2            (u, i, m, b, steps))
#' @export
query.cgm.cyc2.correlated = function (c, m, b, y, steps) query.cgm.cyc2.joint (joint.cgm.cyc2.correlated (c, m, b, y, steps))

#############################################################################
# Three feature dynamic chain: R->I->T.
#############################################################################
#' @export
joint.cgm.dchain3 = function (u = .5, i, m, b, steps = Inf) {
  joint.cgm.dchain3.full (u, i, m, b, m, b, steps)
}

# Seperate m and b parameters for each link.
#' @export
joint.cgm.dchain3.full = function (u = .5, i, m.r.i, b.i, m.i.t, b.t, steps = Inf) {
  transition.j = function (j, r0, i0, t0) {
    e.given.c (j$r, i, b, r0) * e.given.ic2 (j$i, i, m.r.i, b.i, i0, r0) * e.given.ic2 (j$t, i, m.i.t, b.t, t0, i0)
  }
  joint.dynamic.by.pt (c (r=u, i=u, t=u), transition.j, steps)
}

#############################################################################
# Three feature cycle: X->Y->Z->X.
#############################################################################
cgm.cyc3.names = c ('x','y','z')
j.cgm.cyc3 = joint.skeleton (cgm.cyc3.names)

#' @export
joint.cgm.cyc3.driver = function (j, m, i, y, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, x0, y0, z0) {
    e.given.ic2 (j$x, i, m, y, x0, z0) * e.given.ic2 (j$y, i, m, y, y0, x0) * e.given.ic2 (j$z, i, m, y, z0, y0)
  }
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.cgm.cyc3 = function (u = .5, i, m, y, steps = Inf, keep.history = FALSE) {
  j = independent.joint (setNames (c (u, u, u), cgm.cyc3.names))
  joint.cgm.cyc3.driver (j, m, i, y, steps, keep.history)
}

# Same as joint.cgm.cyc3, but initial joint is derived from a chain graph.
#' @export
joint.cgm.cyc3.correlated = function (c, m, b, y, steps = Inf) {
  joint.cgm.cyc3.driver (joint.cm..xy.yz.xz (c, m, b), m, 1, y, steps)
}

q.cgm.cyc3 = joint.query.skeleton (j.cgm.cyc3, max.conditioners = 0)
#' @export
query.cgm.cyc3.joint      = function (j) joint.query.driver (j, q.cgm.cyc3)
#' @export
query.cgm.cyc3            = function (u, i, m, y, steps) query.cgm.cyc3.joint (joint.cgm.cyc3            (u, i, m, y, steps))
#' @export
query.cgm.cyc3.correlated = function (c, m, b, y, steps) query.cgm.cyc3.joint (joint.cgm.cyc3.correlated (c, m, b, y, steps))

#############################################################################
# Four feature cycle: W->X->Y->Z->W.
#############################################################################
#' @export
joint.cgm.cyc4.driver = function (j, m, i, y, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, w0, x0, y0, z0) {
    e.given.ic2 (j$w, i, m, y, w0, z0) * e.given.ic2 (j$x, i, m, y, x0, w0) * e.given.ic2 (j$y, i, m, y, y0, x0) * e.given.ic2 (j$z, i, m, y, z0, y0)
  }
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.cgm.cyc4 = function (u = .5, i, m, y, steps = Inf, keep.history = FALSE) {
  j = independent.joint (setNames (c (u, u, u, u), c('w','x','y','z')))
  joint.cgm.cyc4.driver (j, m, i, y, steps, keep.history)
}

#############################################################################
# Three feature cycle in which every relation is bi-directional: X<->Y<->Z<->X.
#############################################################################
#' @export
joint.cgm.bicyc3 = function (u = .5, i, m, b, steps = Inf) {
  transition.j = function (j, x0, y0, z0) {
    e.given.ic3 (j$x, i, m, m, b, x0, y0, z0) * e.given.ic3 (j$y, i, m, m, b, y0, x0, z0) * e.given.ic3 (j$z, i, m, m, b, z0, x0, y0)
  }
  u.pt = c (1 - u, u); pt = list (x=u.pt, y=u.pt, z=u.pt)
  joint.dynamic.by.pt (pt, transition.j, steps)
}

#' @export
query.cgm.bicyc3 = function (u, i, m, b, steps) query.cgm.cyc3.joint (joint.bicyc3 (u, i, m, b, steps))

#############################################################################
# Three feature cycle with one "external" feature: E->X->Y->Z->X.
# b is the background causes associated with X, y is the background cause associated with Y and Z.
#############################################################################
cgm.ext.cyc3.names = c ('e','x','y','z')
j.cgm.ext.cyc3 = joint.skeleton (cgm.ext.cyc3.names)

#' @export
joint.cgm.ext.cyc3.driver = function (j, m, b, i, y, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, e0, x0, y0, z0) {
    e.given.c (j$e, i, 0, e0) * e.given.ic3 (j$x, i, m, m, b, x0, e0, z0) * e.given.ic2 (j$y, i, m, y, y0, x0) * e.given.ic2 (j$z, i, m, y, z0, y0)
  }
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.cgm.ext.cyc3 = function (e, u = .5, i, m, b, y, steps = Inf, keep.history = FALSE) {
  j = independent.joint (setNames (c (e, u, u, u), cgm.ext.cyc3.names))
  joint.cgm.ext.cyc3.driver (j, m, b, i, y, steps, keep.history)
}

# Same as joint.cgm.ext.cyc3, but initial joint derived from a chain model.
#' @export
joint.cgm.ext.cyc3.correlated = function (c, m, b, y, steps = Inf, keep.history = FALSE) {
  joint.cgm.ext.cyc3.driver (joint.cm.ex..xy.yz.xz (c, m, b), m, b, 1, y, steps, keep.history)
}

#' @export
joint.cgm.ext.cyc3.moralized = function (c, m, b, y, steps = Inf, keep.history = FALSE) {
  joint.cgm.ext.cyc3.driver (joint.cm.ex..xy.yz.xz.moralized (c, m, b), m, b, 1, y, steps, keep.history)
}

q.cgm.ext.cyc3 = joint.query.skeleton (j.cgm.ext.cyc3, max.conditioners = 2)
#q.cgm.ext.cyc3$q$label = c ('wo/EXYZ','wo/EXY','wo/EXZ','wo/EX','wo/EYZ','wo/EY','wo/EZ','wo/E','wo/XYZ','wo/XY','wo/XZ','wo/X','wo/YZ','wo/Y','wo/Z','proto',rep('', 28))
#' @export
query.cgm.ext.cyc3.joint      = function (j) joint.query.driver (j, q.cgm.ext.cyc3)
#' @export
query.cgm.ext.cyc3            = function (e, u, i, m, b, y, steps) query.cgm.ext.cyc3.joint (joint.cgm.ext.cyc3            (e, u, i, m, b, y, steps))
#' @export
query.cgm.ext.cyc3.correlated = function (c, m, b, y, steps)       query.cgm.ext.cyc3.joint (joint.cgm.ext.cyc3.correlated (c, m, b, y, steps))

#############################################################################
# Same as joint.ext.cyc3, but with an irrelevant (causally unrelated) feature added.
#############################################################################
cgm.ext.cyc3.irrel.names = c ('e','i','x','y','z')
j.cgm.ext.cyc3.irrel = joint.skeleton (cgm.ext.cyc3.irrel.names)

#' @export
joint.cgm.ext.cyc3.irrel = function (u, i, m, b, c, steps) {
  j = joint.ext.cyc3 (c, u, i, m, b, steps); j.irrel = data.frame (i = c (0, 1), p = c (1 - c, c))
  joint.w.rownames (merge.independent.joints (list (j, j.irrel))[, c (cgm.ext.cyc3.irrel.names, 'p')])
}

q.cgm.ext.cyc3.irrel = joint.query.skeleton (j.cgm.ext.cyc3.irrel, max.conditioners = 1)
#' @export
query.cgm.ext.cyc3.irrel.joint      = function (j) joint.query.driver (j, q.cgm.ext.cyc3.irrel)
#' @export
query.cgm.ext.cyc3.irrel            = function (u, i, m, b, c, steps) query.cgm.ext.cyc3.irrel.joint (joint.cgm.ext.cyc3.irrel (u, i, m, b, c, steps))

#############################################################################
# Three feature cycle with one "external" feature: E->X->Y->Z->X.
# b is the background causes associated with X, y is the background cause associated with Y and Z.
#############################################################################
cgm.abcd.names = c ('a','b','c','d')
j.cgm.abcd = joint.skeleton (cgm.abcd.names)

#' @export
joint.cgm.abcd.driver = function (j, m, b, i, y, steps = Inf, keep.history = FALSE) {
  transition.j = function (j, a0, b0, c0, d0) {
    e.given.c (j$a, i, 0, a0) *
      e.given.c (j$b, i, 0, b0) *
      e.given.ic3 (j$c, i, m, m, b, c0, a0, d0) *
      e.given.ic3 (j$d, i, m, m, b, d0, b0, c0)
  }
  joint.dynamic (j, transition.j, steps, keep.history)
}

#' @export
joint.cgm.abcd = function (e, u = .5, i, m, b, y, steps = Inf, keep.history = FALSE) {
  j = independent.joint (setNames (c (e, u, u, e), cgm.abcd.names))
  joint.cgm.abcd.driver (j, m, b, i, y, steps, keep.history)
}

# Same as joint.cgm.abcd, but initial joint derived from a chain model.
#' @export
joint.cgm.abcd.correlated = function (c, m, b, y, steps = Inf, keep.history = FALSE) {
  joint.cgm.abcd.driver (joint.cm.ac.bd..cd (c, m, b), m, b, 1, y, steps, keep.history)
}

q.cgm.abcd = joint.query.skeleton (j.cgm.abcd, max.conditioners = 3)
#' @export
query.cgm.abcd.joint = function (j) joint.query.driver (j, q.cgm.abcd)
#' @export
query.cgm.abcd            = function (e, u, i, m, b, y, steps) query.cgm.abcd.joint (joint.cgm.abcd            (e, u, i, m, b, y, steps))
#' @export
query.cgm.abcd.correlated = function (c, m, b, y, steps)       query.cgm.abcd.joint (joint.cgm.abcd.correlated (c, m, b, y, steps))

#############################################################################
# A three element chain in which each adjacent pair is cyclically related.
#############################################################################
#' @export
joint.cgm.bichain3 = function (u = .5, i, m, b, steps = Inf) {
  joint.cgm.bichain3.full (u, i, m, m, m, m, b, b, b, steps)
}

#' @export
joint.cgm.bichain3.full = function (u = .5, i, mxy, myx, myz, mzy, bx, by, bz, steps = Inf) {
  transition.j = function (j, x0, y0, z0) {
    e.given.ic2 (j$x, i, myx, bx, x0, y0) * e.given.ic3 (j$y, i, mxy, mzy, by, y0, x0, z0) * e.given.ic2 (j$z, i, myz, bz, z0, y0)
  }
  u.pt = c (1 - u, u); pt = list (x=u.pt, y=u.pt, z=u.pt)
  joint.dynamic.by.pt (pt, transition.j, steps)
}

#############################################################################
# COMPOSITE MODELS (Independent combinations of the above.)
#############################################################################

#############################################################################
# Cyc2 + CE Composite Model
#############################################################################
j.cgm.cyc2.c1e1 = joint.skeleton (c ('x','y','c','e'))

#' @export
joint.cgm.cyc2.c1e1.full = function (u, m.cyc2, i, y, c, m.c1e1, b, steps) {
  j.cyc = joint.cgm.cyc2 (u, i, m.cyc2, y, steps)
  j.ce  = joint.cgm.c1e1 (c, m.c1e1, b)
  merge.independent.joints (list (j.cyc, j.ce))
}

#' @export
joint.cgm.cyc2.c1e1 = function (u, i, y, c, m, b, steps) {
  joint.cgm.cyc2.c1e1.full (u, m, i, y, c, m, b, steps)
}

#' @export
joint.cgm.cyc2.c1e1.correlated.full = function (c, m.cyc2, m.c1e1, b, y, steps) {
  j.cyc = joint.cgm.cyc2.correlated (c, m.cyc2, b, y, steps)
  j.ce  = joint.cgm.c1e1 (c, m.c1e1, b)
  merge.independent.joints (list (j.cyc, j.ce))
}

#' @export
joint.cgm.cyc2.c1e1.correlated = function (c, m, b, y, steps) {
  joint.cgm.cyc2.c1e1.correlated.full (c, m, m, b, y, steps)
}

q.cgm.cyc2.c1e1 = joint.query.skeleton (j.cgm.cyc2.c1e1, max.conditioners = 0)
#' @export
query.cgm.cyc2.c1e1.joint = function (j) joint.query.driver (j, q.cgm.cyc2.c1e1)
#' @export
query.cgm.cyc2.c1e1                 = function (u, i, y, c, m, b, steps)              query.cgm.cyc2.c1e1.joint (joint.cgm.cyc2.c1e1                 (u, i, y, c, m, b, steps))
#' @export
query.cgm.cyc2.c1e1.full            = function (u, m.cyc2, i, y, c, m.c1e1, b, steps) query.cgm.cyc2.c1e1.joint (joint.cgm.cyc2.c1e1.full            (u, m.cyc2, i, y, c, m.c1e1, b, steps))
#' @export
query.cgm.cyc2.c1e1.correlated      = function (c, m, b, y, steps)                    query.cgm.cyc2.c1e1.joint (joint.cgm.cyc2.c1e1.correlated      (c, m, b, y, steps))
#' @export
query.cgm.cyc2.c1e1.full.correlated = function (c, m.cyc2, m.c1e1, b, y, steps)       query.cgm.cyc2.c1e1.joint (joint.cgm.cyc2.c1e1.correlated.full (c, m.cyc2, m.c1e1, b, y, steps))

#############################################################################
# Double Cyc2 + C1E1 Composite Model
#############################################################################
# Separate parameters for each pair of networks but common scaling parameters.
#' @export
query.cgm.double.cyc2.c1e1 = function (u.w, i.w, y.w, c.w, m.w, b.w, u.s, i.s, y.s, c.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.c1e1 (u.w, i.w, y.w, c.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.c1e1 (u.s, i.s, y.s, c.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q
}

#' @export
query.cgm.double.cyc2.c1e1.correlated = function (c.w, m.w, b.w, c.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.c1e1.correlated (c.w, m.w, b.w, 0, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.c1e1.correlated (c.s, m.s, b.s, 0, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q
}

#############################################################################
# Cyc2 + Chain3 Composite Model
#############################################################################
j.cgm.cyc2.ch3 = joint.skeleton (c ('x','y','r','i',"t"))

#' @export
joint.cgm.cyc2.ch3 = function (u, i, y, c, m, b, steps) {
  cyc = joint.cgm.cyc2 (u, i, m, y, steps)
  ce = joint.cgm.ch3 (c, m, b)
  merge.independent.joints (list (cyc, ce))
}

#' @export
joint.cgm.cyc2.ch3.correlated = function (c, m, b, y, steps) {
  cyc = joint.cgm.cyc2.correlated (c, m, b, y, steps)
  ce = joint.cgm.ch3 (c, m, b)
  merge.independent.joints (list (cyc, ce))
}

q.cgm.cyc2.ch3 = joint.query.skeleton (j.cgm.cyc2.ch3, max.conditioners = 0)
#' @export
query.cgm.cyc2.ch3.joint      = function (j) joint.query.driver (j, q.cgm.cyc2.ch3)
#' @export
query.cgm.cyc2.ch3            = function (u, i, y, c, m, b, steps) query.cgm.cyc2.ch3.joint (joint.cgm.cyc2.ch3            (u, i, y, c, m, b, steps))
#' @export
query.cgm.cyc2.ch3.correlated = function (c, m, b, y, steps)       query.cgm.cyc2.ch3.joint (joint.cgm.cyc2.ch3.correlated (c, m, b, y, steps))

#############################################################################
# Double Cyc2 + Chain3 Composite Model. Separate parameters for each pair of networks ('w' and 's').
#############################################################################
#' @export
query.cgm.double.cyc2.ch3 = function (u.w, i.w, y.w, c.w, m.w, b.w, u.s, i.s, y.s, c.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.ch3 (u.w, i.w, y.w, c.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.ch3 (u.s, i.s, y.s, c.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.cyc2.ch3.correlated = function (c.w, m.w, b.w, c.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.ch3.correlated (c.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.ch3.correlated (c.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#############################################################################
# Cyc2 + Dynamic Chain3 Composite Model
#############################################################################
#' @export
query.cgm.cyc2.dchain3 = function (u, i, m, b, steps) {
  j.cyc = joint.cgm.cyc2 (u, i, m, b, steps)
  j.ch = joint.dchain3 (u, i, m, b, steps)
  merge.cyc2.ch3.queries (j.cyc, j.ch)
}

#############################################################################
# Double Cyc2 + Chain3 Composite Model. Separate parameters for each pair of networks ('w' and 's').
#############################################################################
#' @export
query.cgm.double.cyc2.dchain3 = function (u.w, i.w, m.w, b.w, u.s, i.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.dchain3 (u.w, i.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.dchain3 (u.s, i.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#############################################################################
# Cyc2 + Cyc3 Composite Model
#############################################################################
j.cgm.cyc2.cyc3 = joint.skeleton (c ('ya','yb','za','zb',"zc"))

#' @export
merge.cyc2.cyc3 = function (j.cyc2, j.cyc3) {
  names (j.cyc2) = c('ya','yb',"p"); names (j.cyc3) = c('za','zb','zc',"p")
  merge.independent.joints (list (j.cyc2, j.cyc3))
}

#' @export
joint.cgm.cyc2.cyc3 = function (u, i, m, y, steps) {
  j.cyc2 = joint.cgm.cyc2 (u, i, m, y, steps)
  j.cyc3 = joint.cgm.cyc3 (u, i, m, y, steps)
  merge.cyc2.cyc3 (j.cyc2, j.cyc3)
}

#' @export
joint.cgm.cyc2.cyc3.correlated = function (c, m, b, y, steps) {
  j.cyc2 = joint.cgm.cyc2.correlated (c, m, b, y, steps)
  j.cyc3 = joint.cgm.cyc3.correlated (c, m, b, y, steps)
  merge.cyc2.cyc3 (j.cyc2, j.cyc3)
}

q.cgm.cyc2.cyc3 = joint.query.skeleton (j.cgm.cyc2.cyc3, max.conditioners = 0)
#' @export
query.cgm.cyc2.cyc3.joint      = function (j) joint.query.driver (j, q.cgm.cyc2.cyc3)
#' @export
query.cgm.cyc2.cyc3            = function (u, i, m, y, steps) query.cgm.cyc2.cyc3.joint (joint.cgm.cyc2.cyc3            (u, i, m, y, steps))
#' @export
query.cgm.cyc2.cyc3.correlated = function (c, m, b, y, steps) query.cgm.cyc2.cyc3.joint (joint.cgm.cyc2.cyc3.correlated (c, m, b, y, steps))

#############################################################################
# Cyc2 + Bicyc3 Composite Model
#############################################################################
# Common parameters for networks.
#' @export
query.cgm.cyc2.bicyc3 = function (u, i, m, b, steps) {
  combine.cyc2.cyc3.queries (query.cgm.cyc2 (u, i, m, b, steps), query.cgm.bicyc3 (u, i, m, b, steps))
}

#############################################################################
# Double Cyc2 + Cyc3 Composite Model. Separate parameters for each pair of networks ('w' and 's').
#############################################################################
#' @export
query.cgm.double.cyc2.cyc3 = function (u.w, i.w, m.w, b.w, u.s, i.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.cyc3 (u.w, i.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.cyc3 (u.s, i.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.cyc2.cyc3.full = function (u.w, i.w, m.w, b.w, u.s, i.s, m.s, b.s, steps.w, steps.s) {
  q.w = query.cgm.cyc2.cyc3 (u.w, i.w, m.w, b.w, steps.w); q.w$str = 'w'
  q.s = query.cgm.cyc2.cyc3 (u.s, i.s, m.s, b.s, steps.s); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.cyc2.cyc3.correlated = function (c.w, m.w, b.w, c.s, m.s, b.s, steps) {
  q.w = query.cgm.cyc2.cyc3 (c.w, m.w, b.w, steps); q.w$str = 'w'
  q.s = query.cgm.cyc2.cyc3 (c.s, m.s, b.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#############################################################################
# Double External + Cyc3 Composite Model. Separate parameters for each pair of networks ('w' and 's').
############################################################## ###############
#' @export
query.cgm.double.ext.cyc3 = function (e.w, u.w, i.w, m.w, b.w, y.w, e.s, u.s, i.s, m.s, b.s, y.s, steps) {
  q.w = query.cgm.ext.cyc3 (e.w, u.w, i.w, m.w, b.w, y.w, steps); q.w$str = 'w'
  q.s = query.cgm.ext.cyc3 (e.s, u.s, i.s, m.s, b.s, y.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#' @export
query.cgm.double.ext.cyc3.correlated = function (c.w, m.w, b.w, y.w, c.s, m.s, b.s, y.s, steps) {
  q.w = query.cgm.ext.cyc3.correlated (c.w, m.w, b.w, y.w, steps); q.w$str = 'w'
  q.s = query.cgm.ext.cyc3.correlated (c.s, m.s, b.s, y.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}

#############################################################################
# Double External + Irrelevant + Cyc3 Composite Model. Separate parameters for each pair of networks ('w' and 's').
############################################################## ###############
#' @export
query.cgm.double.ext.cyc3.irrel = function (u.w, i.w, m.w, b.w, c.w, u.s, i.s, m.s, b.s, c.s, steps) {
  q.w = query.cgm.ext.cyc3.irrel (u.w, i.w, m.w, b.w, c.w, steps); q.w$str = 'w'
  q.s = query.cgm.ext.cyc3.irrel (u.s, i.s, m.s, b.s, c.s, steps); q.s$str = 's'
  q = rbind (q.w, q.s)
  rownames(q) = interaction (q$qtype, q$str, q$q)
  q [order (rownames(q)), ]
}



