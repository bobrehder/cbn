#library ("plyr")
#library ("reshape")
#library ('gtools')

ms.beta.default = 1e-10
ms.d.default = .50

# Returns numeric vector that indicting how no.jobs should be allocated to no.cpus.
jobs.per.cpu = function (no.jobs) {
  jobs.per.cpu = rep (floor (no.jobs / no.cpus), no.cpus)
  leftover = no.jobs %% no.cpus
  if (leftover > 0)
    for (cpu in 1:leftover) jobs.per.cpu[cpu] = jobs.per.cpu[cpu] + 1
  jobs.per.cpu[jobs.per.cpu > 0]
}

#######################################################################################################
#####                                                                                             #####
#####   Returns matrix of state transition probabilities.                                         #####
#####                                                                                             #####
#######################################################################################################
# Produeces matrix where each row xi has transition probabilities for state j[xi,]
#' @export
transition.ps = function (j, neighbors=NULL, method='mutate', q.ps=NULL, gx=NULL) {

  mutate.transitions = function (xi) {
    nis = neighbors [[xi]]
    # Compute each neighbor's Hastings ratio, times the probability that we'll sample that neighbor.
    ps.of.xi = rep (0, nrow (j))
    ps.of.xi[nis] = sapply (nis, \(ni) {
      min (c (j$p[ni] * q.ps[ni, xi] / (j$p[xi] * q.ps[xi, ni]), 1)) * q.ps[xi, ni]
    })
    if (any (is.na (ps.of.xi))) {
      print (ps.of.xi)
      browser ()
      stopifnot ('transition.ps: NAs in transition matrix' = !any (is.na (ps.of.xi)))
    }
    # Rest of probability mass goes to current state.
    ps.of.xi[xi] = 1 - sum (ps.of.xi)
    ps.of.xi
  }

  # Transition probabilities based on Gibbs sampling
  gibbs.transitions = function (xi, depth=length (joint.vs (j))) {
    # Recurse down the tree of variables/values in the order specified by vis.
    ps1 = function (vis) {
      recurse = function (xi, vii, ps) {
        stopifnot (rownames (j)[xi] == names (neighbors)[xi])
        vi = vis[vii] # Variable to apply Gibbs update.
        ni = neighbors[[xi]][vi] # New state if Gibbs variable changes.
        new.val.p = j$p[ni] / (j$p[ni] + j$p[xi]) # Probability that it will change.
        if (vii < length (vis))
          ps = ps +
            recurse (ni, vii + 1, ps) * new.val.p +
            recurse (xi, vii + 1, ps) * (1 - new.val.p)
        else { # Recursion has bottomed-out.
          ps[ni] = new.val.p
          ps[xi] = 1 - new.val.p
        }
        ps
      }
      ps.of.xi = recurse (xi, 1, rep (0, nrow (j)))
      ps.of.xi / sum (ps.of.xi)
    }
    # All possible variable orders (but only go to depth specified by depth).
    vis = gtools::permutations (length (joint.vs (j)), depth)
    # Transition probabilities for each order.
    ps.of.xi = plyr::aaply (vis, 1, ps1)
    # Average over orders.
    apply (ps.of.xi, 2, mean)
  }

  gibbs1.transitions = function (xi)
    gibbs.transitions (xi, depth=1)

   if (any (j$p == 0)) {
    # 0s will lead to MH ratios that are NaN.
    print (j)
    browser ()
    stopifnot ('transition.ps: 0s in joint distribution' = !any (j$p ==0))
   }

  j = joint.normalized (j) # Just in case
  nr = nrow (j)
  if (is.null (neighbors) & is.null (q.ps)) {
    # Special faster handling for flat proposal distribution.
    neighbors = setNames (lapply (1:nr, \(xi) seq (1, nr)[-xi]), rownames (j))
    flat.p = 1 / (nr - 1)
    q.ps = matrix (rep (flat.p, nr **2), ncol=nr)
    diag (q.ps) = 0
  }
  else {
    if (is.null (neighbors))
      # By default, all nodes (states) can be proposed.
      neighbors = setNames (lapply (1:nr, \(xi) seq (1, nr)[-xi]), rownames (j))
    if (is.null (q.ps)) {
      # By default, proposal distribution is uniform over neighbors.
      q.ps = sapply (neighbors, \(nis) {
        sapply (1:nr, \(ni) if (ni %in% nis) 1 / length (nis) else 0)
      })
    }
    else
      stopifnot (method == 'mutate') # q.ps only applies for mutation sampler.
  }

  transition.funs = list (mutate=mutate.transitions, gibbs=gibbs.transitions, gibbs1=gibbs1.transitions)
  stopifnot (!is.null (method) & method %in% names (transition.funs))
  ms.transitions.in.parallel = if (exists ('ms.transitions.in.parallel', where=1)) get ('ms.transitions.in.parallel', pos=1) else F
  transition.ps = plyr::laply (1:nr, transition.funs[[method]], .parallel=ms.transitions.in.parallel)

  if (!is.null (gx)) {
    jc = joint.conditionalized (j, gx)
    transition.ps = sapply (1:nr, \(r)
      if (jc[r,]$p == 0) rep (0, nr) else transition.ps[,r]
    )
    transition.ps = t (apply (transition.ps, 1, \(ps)
      ps / sum (ps)
    ))
  }
  transition.ps
}

#######################################################################################################
#####                                                                                             #####
#####   Mutation sampler function, takes in 5 parameters:                                         #####
#####     - dist:       the joint distribution to sample over                                     #####
#####     - chainLen:   length of one chain                                                       #####
#####     - nChains:    number of runs (number of chains)                                         #####
#####     - bias:       start at outside nodes, or start randomly anywhere in the space?          #####
#####     - propStruct: use proposal structure, or sample from any point at random?               #####
#####                                                                                             #####
#####   function ms will start at a some point in the joint, and jump to another point based      #####
#####   on the MH rule. The proposal structure looks as follows, where every line drawn between   #####
#####   nodes means that they are 1 switch away from each other (and thus accessible by our       #####
#####   proposal structure)                                                                       #####
#####                                                                                             #####
#####               001 - 011                                                                     #####
#####             /     X     \                                                                   #####
#####         000 - 010   101 - 111                                                               #####
#####             \     X     /                                                                   #####
#####               100 - 110                                                                     #####
#####                                                                                             #####
#####   Having a small "chainLen" parameter implies a large bias, since there is less time to     #####
#####   escape from a local region. nChains does not change the bias, just reduces the variance.  #####
#####                                                                                             #####
#######################################################################################################
ms.sample.in.parallel = FALSE

#' @export
ms = function (
    j, chainLen, nChains, bias, propStruct, beta=ms.beta.default, d=ms.d.default, neighbors=NULL, method='mutate', q.ps=NULL, gx=NULL
) {

  sample.one.cpu = function (nChains) {
    # Precomputing random numbers to access next rows
    visits = rep (beta, no.states) # should be > 0 to avoid na's, shouldn't matter
    # Number of times to simulate the experiment
    for (simNum in 1:nChains) {
      # pick state to start sampling
      current = sample (stating.states, 1, prob=starting.state.dist)
      # run one chain
      for (t in 1:chainLen) {
        visits[current] <- visits[current] + 1  # counts the starting point
        current = sample (1:no.states, 1, prob=transition.ps[current,])
      }
    }
    return (visits / sum (visits))
  }

  stopifnot (nChains > 0 & chainLen > 0)
  no.states <- nrow(j)
  if (bias) {
    # if bias is requested, then only start at 000 or 111
    stating.states = c (1,no.states)
    starting.state.dist = c (1 - d, d)
  }
  else {
    # else randomly sample starting point
    stating.states = 1:no.states
    starting.state.dist = rep (1/no.states,no.states)
  }
  if (propStruct)
    stopifnot (!is.null (neighbors))
  else
    neighbors <- NULL
  # precompute transition probability of any state to any other state
  transition.ps = transition.ps (j, neighbors, method, q.ps, gx)
  # allocate chains to cpus
  chains.per.cpu = jobs.per.cpu (nChains)
  visits <- plyr::ldply (chains.per.cpu, sample.one.cpu, .parallel=ms.sample.in.parallel, .inform=F)
  # average over cpus
  visits = apply (visits, 2, mean)
  stopifnot (equal.within.tol (sum (visits), 1))
  visits = visits / sum (visits)

  #displaying
  a <- rbind(t(j[,"p"]),visits) # concatenating the output of the normative values and simulation values
  a <- rbind(a, a[2,]-a[1,])           # computing the difference between the two
  rownames(a) <- c("true","mcmc","diff")
  colnames(a) <- rownames (j)
  return(a)
}

numRuns <- 100       # number of times to run the simulation
chainLen <- 100      # length of chain
nChains <- 10        # number of chains
var1 <- 'za'         # variables to test correlation
var2 <- 'zb'         # variables to test correlation
propStruct=TRUE      # should we use the proposal structure?
bias=FALSE           # should we start at the ends?

########################################################################################
###########          Gives a distribution of participants                    ###########
###########                                                                  ###########
########### - Introduces a new parameter "numRuns" to designate how many     ###########
###########   participants to simulate                                       ###########
########################################################################################
#' @export
msDist <- function(dist, chainLen, nChains, bias, propStruct, numRuns) {
    c <- data.frame()
    for (t in 1:numRuns) {
        b <- ms (j=dist, chainLen=chainLen, nChains=nChains, bias=bias, propStruct=propStruct)
        #c[t,] <- b[2,]
        c <- rbind(c, b[2,])
        if (t%%100==0) print(t)
    }

    d <- melt(c)
    plot(d[,1],jitter(d[,2]), ylim=c(0,1), xaxt='n')

    lines(1:length(dist$p),dist$p,col="red")

    title(main=paste0(if(bias==FALSE)"un","biased distribution with", if(propStruct==FALSE)"out"," proposal structure\n",
                      chainLen," chain length, ",nChains," chains"))

    axislabels <- rep(0,nrow(dist))
    for (i in 1:(nrow(dist))) axislabels[i] <- (paste(dist[i,1:ncol(dist)-1],sep="",collapse=""))
    axis(1,at=1:length(dist$p),labels= axislabels)
    return(d)
}
#msDist(dist,chainLen,nChains,bias,propStruct,beta,numRuns)

###########################################################################################
####### For each entry in joint j, compute its neighbors (entries that differ by     ######
####### one binary variable).                                                        ######
###########################################################################################
#' @export
neighbors.of.j = function (j) {
  neigbors.of.xi = function (xi) {
    flip1 = function (vi) {
      substr (xi.rowname, vi, vi) = if (substr (xi.rowname, vi, vi) == '1') '0' else '1';
      xi.rowname
    }
    xi.rowname = rownames (j)[xi]
    # Get rownames of neighbors.
    ns.of.xi = sapply (1:length (joint.vs (j)), flip1)
    # Convert to row numbers.
    sapply (ns.of.xi, function (n) seq (1, nrow (j))[which (n == rownames (j))])
  }
  j = joint.w.rownames (j)
  setNames (lapply (1:nrow (j), neigbors.of.xi), rownames (j))
}

######################################################################################
#######     Gets joints and queries for specific causal networks.              ######
######################################################################################

# One cause, one effect.
#' @export
joint.c1e1.neighbors = neighbors.of.j (j.cgm.c1e1)
#' @export
joint.ms.c1e1 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.c1e1(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct=propStruct,neighbors=joint.c1e1.neighbors)[2,]
  return (j)
}

# Common cause with two effects.
#' @export
joint.c1e2.neighbors = neighbors.of.j (j.cgm.c1e2)
#' @export
joint.ms.c1e2 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.c1e2(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.c1e2.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.c1e2 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.c1e2.joint (joint.ms.c1e2 (c,m,b,chainLen,nChains,bias,propStruct))

# Common cause with two effects (with names = x, ya, and yb).
#' @export
joint.c1e2.xy.neighbors = neighbors.of.j (j.cgm.c1e2.xy)
#' @export
joint.ms.c1e2.xy <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.c1e2.xy(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.c1e2.xy.neighbors)[2,]
  return (j)
}

# Chain3
joint.ch3.xy.neighbors = neighbors.of.j (j.cgm.ch3.xy)

# Common effect.
#' @export
joint.ic2e1.neighbors = neighbors.of.j (j.cgm.c2e1)
#' @export
joint.ms.ic2e1 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ic2e1.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.ic2e1 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.c2e1.joint (joint.ms.ic2e1 (c,m,b,chainLen,nChains,bias,propStruct))

# Common effect with xy names.
#' @export
joint.ic2e1.xy.neighbors = neighbors.of.j (j.cgm.c2e1.xy)
#' @export
joint.ms.ic2e1.xy <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1.xy(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ic2e1.xy.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.ic2e1.xy <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.c2e1.joint (joint.ms.ic2e1.xy (c,m,b,chainLen,nChains,bias,propStruct))

# Common effect (with names = x, ya, and yb).
joint.c2e1.xy.neighbors = neighbors.of.j (j.cgm.c2e1.xy)
#' @export
joint.ms.ic2e1.xy <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1.xy(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,neighbors=joint.c2e1.xy.neighborst)[2,]
  return (j)
}

#' @export
joint.ms.ic2e1.full <- function (ca,cb,ma,mb,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1.full(ca,cb,ma,mb,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct)[2,]
  return (j)
}

# Three element chains.
joint.ch3.neighbors = neighbors.of.j (j.cgm.ch3)
joint.ch3.xyz.neighbors = neighbors.of.j (j.cgm.ch3.xyz)
#' @export
joint.ms.ch3 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ch3(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ch3.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.ch3 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.ch3.joint (joint.ms.ch3 (c,m,b,chainLen,nChains,bias,propStruct))

# Common cause with three effects.
joint.c1e3.neighbors = neighbors.of.j (j.cgm.c1e3)
#' @export
joint.ms.c1e3 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.c1e3(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.c1e3.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.c1e3 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.c1e3.joint (joint.ms.c1e3 (c,m,b,chainLen,nChains,bias,propStruct))

# Common effect with three causes.
joint.ic3e1.neighbors = neighbors.of.j (j.cgm.ic3e1)
#' @export
joint.ms.ic3e1 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic3e1(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ic3e1.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.ic3e1 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.ic3e1.joint (joint.ms.ic3e1 (c,m,b,chainLen,nChains,bias,propStruct))

# Four element chains.
joint.ch4.neighbors = neighbors.of.j (j.cgm.ch4)
#' @export
joint.ms.ch4 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ch4(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ch4.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.ch4 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.ch4.joint (joint.ms.ch4 (c,m,b,chainLen,nChains,bias,propStruct))

# A 122 structure
joint.122.neighbors = neighbors.of.j (j.cgm.122)
#' @export
joint.ms.122 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.122.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.122 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.122.joint (joint.ms.122 (c,m,b,chainLen,nChains,bias,propStruct))

# A 221 structure.
joint.221.neighbors = neighbors.of.j (j.cgm.221)
#' @export
joint.ms.221 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.221.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.221 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.221.joint (joint.ms.221 (c,m,b,chainLen,nChains,bias,propStruct))

# A 212 structure.
joint.212.neighbors = neighbors.of.j (j.cgm.212)
#' @export
joint.ms.212 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.212(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.212.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.212 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.212.joint (joint.ms.212 (c,m,b,chainLen,nChains,bias,propStruct))

# A 311 structure.
joint.311.neighbors = neighbors.of.j (j.cgm.311)
#' @export
joint.ms.311 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.311(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.311.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.311 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.311.joint (joint.ms.311 (c,m,b,chainLen,nChains,bias,propStruct))

joint.ch3.i2.neighbors = neighbors.of.j (j.cgm.ch3.i2)

# A 113 structure.
joint.113.neighbors = neighbors.of.j (j.cgm.113)
#' @export
joint.ms.113 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.113(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.113.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.113 <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.113.joint (joint.ms.113 (c,m,b,chainLen,nChains,bias,propStruct))

# Student network.
joint.student.neighbors = neighbors.of.j (j.cgm.student)
#' @export
joint.ms.student <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.student(c,m,b)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.student.neighbors)[2,]
  return (j)
}
#' @export
samplerQuery.student <- function (c,m,b,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default)
  query.cgm.student.joint (joint.ms.student (c,m,b,chainLen,nChains,bias,propStruct))

# A ic2e1 + cc2e1 network.
joint.ic2e1.cc2e1.neighbors = neighbors.of.j (j.cgm.c2e1.c2e1)
#' @export
joint.ms.ic2e1.cc2e1 <- function (c1,m1,b1,c2,m2,b2,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1.cc2e1(c1, m1, b1, c2, m2, b2)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ic2e1.cc2e1.neighbors)[2,]
  return (j)
}

# Double ic2e1 network.
joint.ic2e1.ic2e1.neighbors = neighbors.of.j (j.cgm.c2e1.c2e1)
#' @export
joint.ms.ic2e1.ic2e1 <- function (c1,m1,b1,c2,m2,b2,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.ic2e1.ic2e1(c1, m1, b1, c2, m2, b2)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.ic2e1.ic2e1.neighbors)[2,]
  return (j)
}

# Double cc2e1 network.
joint.cc2e1.cc2e1.neighbors = neighbors.of.j (j.cgm.c2e1.c2e1)
#' @export
joint.ms.cc2e1.cc2e1 <- function (c1,m1,b1,c2,m2,b2,chainLen,nChains,bias=T,propStruct=T,beta=ms.beta.default) {
  j   = joint.cgm.cc2e1.cc2e1(c1, m1, b1, c2, m2, b2)
  j$p = ms (j,chainLen,nChains,bias,propStruct,beta,neighbors=joint.cc2e1.cc2e1.neighbors)[2,]
  return (j)
}

########################################################################################
#######            Returns expected joint without sampling                       ######
########################################################################################
#' @export
joint.ms.generic = function (
    j, chainLen, neighbors=NULL, bias=T, prototypes=c (nrow (j), 1), beta=ms.beta.default,
    d=1 / length (prototypes), method='mutate', q.ps=NULL, chain.fun
) {

  nr = nrow (j)
  # Each row xi has transition probabilities for state j[xi,]
  j = joint.normalized (j)
  transition.ps = transition.ps (j, neighbors, method, q.ps)
  #browser ()
  if (bias & length (prototypes) > 0) {
    # Assign initial probability mass to prototypes.
    if (is.data.frame (prototypes)) {
      stopifnot ('Prototypes incommensurable with joint ' = joints.commensurable (j, prototype))
      ps = prototypes$p
    }
    else {
       if (is.character (prototypes[1]))
         # Row names to row numbers.
         prototypes = sapply (prototypes, \(rn) which (rn == rownames (j)))
       ps = rep (0, nr)
       if (length (prototypes) == 1) {
         ps[prototypes[1]] = 1
       }
       else if  (length (prototypes) > 1) {
         # Parameter d determines the relative mass to the first prototype.
         # (When there are two, the remaining mass (1-d) goes to the second prototype.)
         ps[prototypes[1]] = d
         ps[prototypes[2:length (prototypes)]] = (1 - d) / (length (prototypes) - 1)
       }
    }
  }
  else
    # Uniform
    ps = rep (1 / nr, nr)

  # Run the chain
  j$p = as.vector (do.call (chain.fun, list (ps, transition.ps)))
  # Apply beta prior
  j$p = j$p * chainLen + beta
  j$p = j$p / sum (j$p)
  j
}

#' @export
joint.ms.exact = function (
    j, chainLen, neighbors=NULL, bias=T, prototypes=c (nrow (j), 1), beta=ms.beta.default,
    d=1 / length (prototypes), method='mutate', q.ps=NULL
) {

  chain.fun = function (ps, transition.ps) {
    if (chainLen > 1) {
      visits = cur.ps = matrix (ps, nrow=1)
      # Run the chain.
      for (i in 2:ceiling (chainLen)) {
        prev.visits = visits
        cur.ps = cur.ps %*% transition.ps # Expected probabilities at next iteration.
        visits = visits + cur.ps # Running sum of expected no. of visits to each state.
      }
      # Compute weighted average of vists at chainLen and (chainLen - 1).
      w = chainLen %% 1
      if (w > 0)
        visits = w * visits + (1 - w) * prev.visits
      ps = visits / sum (visits) # Normalize
    }
    ps
  }

  stopifnot (chainLen >= 1)
  if (chainLen == Inf)
    j
  else
    joint.ms.generic (j, chainLen, neighbors, bias, prototypes, beta, d, method, q.ps, chain.fun=chain.fun)
}

# Lambda is parameter of a Poisson distribution over chain lengths.
# Since chain lengths are at least 2, so too must be lambda
# (i.e., actual Poisson distribution parameter is lambda - 2).
#' @export
joint.ms.poisson = function (
    j, lambda, neighbors=NULL, bias=T, prototypes=c (nrow (j), 1), beta=ms.beta.default,
    d=1 / length (prototypes), method='mutate', q.ps=NULL
) {
  chain.fun = function (ps, transition.ps) {
    ps = matrix (ps, nrow=1)
    stopifnot (lambda >= 2)
    lambda = lambda - 2 # Distribution over possible chain lengths (2, 3, ..)
    max.steps = qpois (.999, lambda) # Almost all of the probability mass.
    p.per.chain.length = dpois (0:max.steps, lambda)
    p.per.chain.length = p.per.chain.length / sum (p.per.chain.length) # Normalize
    ps.weighted = 0
    expected.no.visits = ps
    for (i in 1:length (p.per.chain.length)) {
      ps = ps %*% transition.ps
      # Contribution at chain length i + 1
      expected.no.visits = expected.no.visits + ps
      joint.ps.at.length = expected.no.visits / sum (expected.no.visits)
      ps.weighted = ps.weighted + joint.ps.at.length * p.per.chain.length[i]
    }
    stopifnot (equal.within.tol (sum (ps.weighted, na.rm=T), 1))
    ps.weighted / sum (ps.weighted, na.rm=T) # Normalize, just in case.
  }

  joint.ms.generic (j, lambda, neighbors, bias, prototypes, beta, d, method, q.ps, chain.fun=chain.fun)
}

#' @export
conditional.proposal.distribution = function (j, gx, neighbors, condition.true.weight=10) {
  ps1 = function (nis) {
    ps = rep (0, nrow (j))
    ps[nis] = sapply (nis, \(ni) if (j[ni,]$p == 0) 1 else condition.true.weight)
    ps = ps / sum (ps)
  }
  if (!is.null (gx))
    j = joint.conditionalized (j, gx)
  plyr::laply (neighbors, ps1)
}

# One cause, one effect.
#' @export
joint.ms.c1e1.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e1.neighbors else NULL
  joint.ms.exact (joint.cgm.c1e1 (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.c1e1.poisson = function (c, m, b, chainLen, d=ms.d.default, propStruct=T, bias=T, beta=ms.beta.default, method='mutate') {
  neighbors = if (propStruct) joint.c1e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.c1e1 (c, m, b), chainLen, neighbors, bias=bias, d=d, beta=beta, method=method)
}

# Common cause with two effects.
#' @export
joint.ms.c1e2.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e2.neighbors else NULL
  #joint.ms.exact (joint.cgm.c1e2 (c, m, b), chainLen, neighbors, bias=bias, d=d, beta=beta, method=method)
  joint.ms.exact (joint.cgm.c1e2 (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.c1e2.poisson = function (c, m, b, chainLen, d=ms.d.default, propStruct=T, bias=T, beta=ms.beta.default, method='mutate') {
  neighbors = if (propStruct) joint.c1e2.neighbors else NULL
  joint.ms.poisson (joint.cgm.c1e2 (c, m, b), chainLen, neighbors, bias=bias, d=d, beta=beta, method=method)
}

# Common cause with two effects (with names = x, ya, and yb).
#joint.ms.c1e2.xy.exact = function (c, m, b, chainLen, d=ms.d.default, propStruct=T, bias=T, beta=ms.beta.default, method='mutate') {
#  neighbors = if (propStruct) joint.c1e2.xy.neighbors else NULL
#  joint.ms.exact (joint.cgm.c1e2.xy (c, m, b), chainLen, neighbors, bias=bias, d=d, beta=beta, method=method)
#}
#joint.ms.c1e2.xy.poisson = function (c, m, b, lambda, d=ms.d.default, propStruct=T, bias=T, beta=ms.beta.default, method='mutate') {
#  neighbors = if (propStruct) joint.c1e2.xy.neighbors else NULL
#  joint.ms.poisson (joint.cgm.c1e2.xy (c, m, b), lambda, neighbors, bias=bias, d=d, beta=beta, method=method)
#}

#' @export
joint.ms.c1e2.xy.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e2.xy.neighbors else NULL
  joint.ms.exact (joint.cgm.c1e2.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.c1e2.xy.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e2.xy.neighbors else NULL
  joint.ms.poisson (joint.cgm.c1e2.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Chain
#' @export
joint.ms.ch3.xy.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xy.neighbors else NULL
  joint.ms.exact (joint.cgm.ch3.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ch3.xy.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xy.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch3.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ch3.xyz.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xyz.neighbors else NULL
  joint.ms.exact (joint.cgm.ch3.xyz (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ch3.xyz.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xyz.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch3.xyz (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Common effect with independent causes.
#' @export
joint.ms.ic2e1.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.neighbors else NULL
  joint.ms.exact (joint.cgm.ic2e1 (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ic2e1.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.ic2e1 (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Common effect with independent causes (with names = x, ya, and yb).
#' @export
joint.ms.ic2e1.xy.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c2e1.xy.neighbors else NULL
  joint.ms.exact (joint.cgm.ic2e1.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ic2e1.xy.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c2e1.xy.neighbors else NULL
  joint.ms.poisson (joint.cgm.ic2e1.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Common effect with conjunctive causes (with names = x, ya, and yb).
#' @export
joint.ms.cc2e1.xy.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c2e1.xy.neighbors else NULL
  joint.ms.exact (joint.cgm.cc2e1.xy (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.cc2e1.xy.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e2.xy.neighbors else NULL
  joint.ms.poisson (joint.cgm.cc2e1.xy (c, m, b), chainLen, neighbors, ...)
}

# Three element chain.
#' @export
joint.ms.ch3.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.neighbors else NULL
  joint.ms.exact (joint.cgm.ch3 (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ch3.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch3 (c, m, b), chainLen, neighbors=neighbors, ...)
}

#' @export
joint.ms.ch3.xyz.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xyz.neighbors else NULL
  joint.ms.exact (joint.cgm.ch3.xyz (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.ch3.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.xyz.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch3.xyz (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Common cause with three effects.
#' @export
joint.ms.c1e3.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e3.neighbors else NULL
  joint.ms.exact (joint.cgm.c1e3 (c, m, b), chainLen, neighbors=neighbors, ...)
}
#' @export
joint.ms.c1e3.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.c1e3.neighbors else NULL
  joint.ms.poisson (joint.cgm.c1e3 (c, m, b), chainLen, neighbors=neighbors, ...)
}

# Common effect with three causes
#' @export
joint.ms.ic3e1.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic3e1.neighbors else NULL
  joint.ms.exact (joint.cgm.ic3e1 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.ic3e1.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic3e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.ic3e1 (c, m, b), chainLen, neighbors, ...)
}

# Four element chain.
#' @export
joint.ms.ch4.exact = function (c, m, b, chainLen,  propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch4.neighbors else NULL
  joint.ms.exact (joint.cgm.ch4 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.ch4.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch4.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch4 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.122.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.122.neighbors else NULL
  joint.ms.exact (joint.cgm.122 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.122.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.122.neighbors else NULL
  joint.ms.poisson (joint.cgm.122 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.221.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.221.neighbors else NULL
  joint.ms.exact (joint.cgm.221 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.221.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.221.neighbors else NULL
  joint.ms.poisson (joint.cgm.221 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.212.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.212.neighbors else NULL
  joint.ms.exact (joint.cgm.212 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.212.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.212.neighbors else NULL
  joint.ms.poisson (joint.cgm.212 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.311.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.311.neighbors else NULL
  joint.ms.exact (joint.cgm.311 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.311.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.311.neighbors else NULL
  joint.ms.poisson (joint.cgm.311 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.ch3.i2.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.i2.neighbors else NULL
  joint.ms.exact (joint.cgm.ch3.i2 (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.ch3.i2.poisson = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ch3.i2.neighbors else NULL
  joint.ms.poisson (joint.cgm.ch3.i2 (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.student.exact = function (c, m, b, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.student.neighbors else NULL
  joint.ms.exact (joint.cgm.student (c, m, b), chainLen, neighbors, ...)
}
#' @export
joint.ms.student.poisson = function (c, m, b, chainLen, d=ms.d.default, propStruct=T, ...) {
  neighbors = if (propStruct) joint.student.neighbors else NULL
  joint.ms.poisson (joint.cgm.student (c, m, b), chainLen, neighbors, ...)
}

#' @export
joint.ms.ic2e1.cc2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.cc2e1.neighbors else NULL
  joint.ms.exact (joint.cgm.ic2e1.cc2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.ic2e1.cc2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.ic2e1.xy.exact (c1, m1, b1, chainLen, ...),
    joint.ms.cc2e1.xy.exact (c2, m2, b2, chainLen, ...)
  )

#' @export
joint.ms.ic2e1.cc2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.cc2e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.ic2e1.cc2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.ic2e1.cc2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.ic2e1.xy.poisson (c1, m1, b1, chainLen, ...),
    joint.ms.cc2e1.xy.poisson (c2, m2, b2, chainLen, ...)
  )

#' @export
joint.ms.ic2e1.ic2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.ic2e1.neighbors else NULL
  joint.ms.exact (joint.cgm.ic2e1.ic2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.ic2e1.ic2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.ic2e1.xy.exact (c1, m1, b1, chainLen, ...),
    joint.ms.ic2e1.xy.exact (c2, m2, b2, chainLen, ...)
  )

#' @export
joint.ms.ic2e1.ic2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.ic2e1.ic2e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.ic2e1.ic2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.ic2e1.ic2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.ic2e1.xy.poisson (c1, m1, b1, chainLen, ...),
    joint.ms.ic2e1.xy.poisson (c2, m2, b2, chainLen, ...)
  )

#' @export
joint.ms.cc2e1.cc2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.cc2e1.cc2e1.neighbors else NULL
  joint.ms.exact (joint.cgm.cc2e1.cc2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.cc2e1.cc2e1.exact = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.cc2e1.xy.exact (c1, m1, b1, chainLen, ...),
    joint.ms.cc2e1.xy.exact (c2, m2, b2, chainLen, ...)
  )

#' @export
joint.ms.cc2e1.cc2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, propStruct=T, ...) {
  neighbors = if (propStruct) joint.cc2e1.cc2e1.neighbors else NULL
  joint.ms.poisson (joint.cgm.cc2e1.cc2e1 (c1, m1, b1, c2, m2, b2), chainLen, neighbors, ...)
}
#' @export
query.ms.cc2e1.cc2e1.poisson = function (c1, m1, b1, c2, m2, b2, chainLen, ...)
  query.cgm.c2e1.c2e1.subjoints (
    joint.ms.cc2e1.xy.poisson (c1, m1, b1, chainLen, ...),
    joint.ms.cc2e1.xy.poisson (c2, m2, b2, chainLen, ...)
  )














