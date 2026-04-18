#############################################################################
# Basic functions that return the probability of the state of an effect variable
# given the state of its causes for several types of integration functions.
# Larger CGMs are constructed out of these basic units.
#############################################################################

#############################################################################
# Generic routine for multiple independent causes.
# Returns the probability that effect variable e is in it current state as a function
#   of the state of its causes (ics) and the strength of the causal relations (ms).
# Runs in either univariate (length (e) == 1) or multivariate (length (e) > 1) mode.
#   If univariate, ics is a vector of the state of e's causes.
#   If multivariate, ics is a list (length equal to e), each element of which is vector of e's causes.
#     If ics is a data frame, its rows will first get converted to a list.
#############################################################################
#' @export
e.given.icn.generic  = function (e, ms, ics, pe1.fun) {
  if (length (e) == 1) {
    stopifnot (mode (ics) == 'numeric', length (ms) == length (ics))
    p1s = pe1.fun (ics)
  }
  else {
    if (class (ics) == 'data.frame' | class (ics) == 'matrix')
      ics = alply (ics, 1, unlist)
    stopifnot (length (e) == length (ics), length (ms) == length (ics[[1]]))
    p1s = sapply (ics, pe1.fun)
  }
  ifelse (e, p1s, 1 - p1s)
}

# Probability of an effect given n independent causes (power interpretation).
#' @export
e.given.icn  = function (e, ms, b, ics) {
  pe1  = function (ics) {
    ms.inh = ms[ms < 0 & ics == 1] # Just the inhibitory causes that are present.
    ms.gen = c (ms[ms > 0 & ics == 1], b) # Just the generative causes that are present.
    # Inhibitory relations reduce the power of the generative ones.
    power.reduction = prod (1 - (-ms.inh))
    # The probability that the cause is present is 1 minus the
    # probability that it is absent, which is the conjunction
    # of the probability that each cause failed to produce it.
    1 - prod (1 - ms.gen * power.reduction)
  }
  stopifnot (all (abs (ms) <= 1))
  e.given.icn.generic (e, ms, ics, pe1)
}

# Probability of an effect given n independent causes (linear interpretation).
#' @export
e.given.icn.linear  = function (e, ws, w0, ics) {
  pe1  = function (ics) {
    ics = ifelse (ics == 1, 1, -1)
    1 / (1 + exp (-(sum (ws * ics) + w0)))
  }
  e.given.icn.generic (e, ws, ics, pe1)
}

#############################################################################
# Generic routine for multiple conjunctive causes.
#############################################################################
#' @export
e.given.ccn.generic  = function (e, m, b, ccs, icn.fun) {
  # Compute if all the conjunctive causes are present.
  if (length (e) == 1)
    cc = as.numeric (all (ccs == 1))
  else {
    if (class (ccs) == 'data.frame' | class (ccs) == 'matrix')
      ccs = alply (ccs, 1, unlist)
    cc = as.numeric (sapply (ccs, function (cc1) all (cc1 == 1)))
  }
 icn.fun (e, m, b, cc)
}

#' @export
e.given.ccn = function (e, mcc, b, ccs)
  e.given.ccn.generic (e, mcc, b, ccs, e.given.icn)
#' @export
e.given.ccn.linear = function (e, wcc, w0, ccs)
  e.given.ccn.generic (e, wcc, w0, ccs, e.given.icn.linear)

#############################################################################
# Probability of an effect given two causes that have both an independent and interactive effect
#############################################################################
#' @export
e.given.xcn.generic  = function (e, ws, wcc, w0, ccs, icn.fun) {
  # Compute if all the conjunctive causes are present.
  if (length (e) == 1)
    ccs = c (ccs, as.numeric (all (ccs == 1)))
  else {
    if (class (ccs) == 'data.frame' | class (ccs) == 'matrix')
      ccs = alply (ccs, 1, unlist)
    sapply (ccs, \(cc1) c (cc1, as.numeric (all (cc1 == 1))))
  }
  icn.fun (e, c (ws, wcc), w0, ccs)
}

#' @export
e.given.xcn = function (e, m, mcc, b, ccs)
  e.given.xcn.generic (e, m, mcc, b, ccs, e.given.icn)
#' @export
e.given.xcn.linear = function (e, ws, wcc, w0, ccs)
  e.given.xcn.generic (e, ws, wcc, w0, ccs, e.given.icn.linear)

#############################################################################
# Generic routine for multiple independent causes and a single set of conjunctive causes.
#############################################################################
#' @export
e.given.icn.ccn.generic  = function (e, ims, cm, b, ics, ccs, icn.fun) {
  # Compute if all the conjunctive causes are present.
  if (length (e) == 1) {
    cc = as.numeric (all (ccs == 1))
    ics = c (ics, cc)
  }
  else {
    if (class (ccs) == 'data.frame' | class (ccs) == 'matrix')
      ccs = alply (ccs, 1, unlist)
    cc = as.numeric (sapply (ccs, function (cc1) all (cc1 == 1)))
    ics = cbind (ics, cc)
  }
  ims = c (ims, cm)
  icn.fun (e, ims, b, ics)
}

#' @export
e.given.icn.ccn = function (e, ims, cm, b, ics, ccs)
  e.given.icn.ccn.generic (e, ims, cm, b, ics, ccs, e.given.icn)
#' @export
e.given.icn.ccn.linear = function (e, ims, cm, b, ics, ccs)
  e.given.icn.ccn.generic (e, ims, cm, b, ics, ccs, e.given.icn.linear)

#############################################################################
# Other miscellaneous integration functions.
#############################################################################

# Probability of an effect given a single cause and a disabler.
#' @export
e.given.cd  = function (e, m, d.m, b, c.state, d.state) {
  e0.wo.d = e.given.icn (0, m, b, c.state)
  e0.w.d = e.given.icn (0, 0, b, c.state)
  p0s = ifelse (d.state == 1, d.m * e0.w.d + (1 - d.m) * e0.wo.d, e0.wo.d)
  ifelse (e == 1, 1 - p0s, p0s)
}

# Probability of an effect given two independent causes (ica and icb) with a shared "enabler".
#' @export
e.given.ic2en1  = function (e, ma, mb, b, ica, icb, en) {
  p0s = (1 - ma)**(ica * en) * (1 - mb)**(icb * en) * (1 - b)
  ifelse (e == 1, 1 - p0s, p0s)
}

# An effect conditioned on four causes consisting of a pair of conjunctive causes (as a function of parameters ma, mb, and b).
#' @export
e.given.cc2cc2  = function (e, ma, mb, b, cca1, cca2, ccb1, ccb2) {
  ica = as.numeric (cca1 == 1 & cca2 == 1)
  icb = as.numeric (ccb1 == 1 & ccb2 == 1)
  if (length (e) == 1)
    icn = c (icb, icc)
  else
    icn = cbind (icb, icc)
  e.given.icn (e, c (ma, mb), b, icn)
}

# An effect conditioned on two conjunctive pairs and one independent cause.
#' @export
e.given.ic1cc2cc2  = function (e, mi, mca, mcb, b, ic, cca1, cca2, ccb1, ccb2) {
  icb = as.numeric (cca1 == 1 & cca2 == 1)
  icc = as.numeric (ccb1 == 1 & ccb2 == 1)
  if (length (e) == 1)
    icn = c (ic, icb, icc)
  else
    icn = cbind (ic, icb, icc)
  e.given.icn (e, c (mi, mca, mcb), b, icn)
}

