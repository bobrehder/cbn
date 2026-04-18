library (cbn)

test.markov.condition = function (j) {
  # Effects ea and eb should be independent conditioned on c
  j = joint.conditionalized (j, x=c (c=1))
  cat ('Log odds (ea, eb) =', lod (j, 'ea', 'eb'), '(should be 0).\n')
}

# As an example, compute normative joint distribution for a common cause CBN
# that has one common cause and four effects.
normative.joint.distr = joint.cgm.c1e4 (c=2/3, m=.75, b=.2)

cat ('Test Markov condition for normative joint:\n')
test.markov.condition (normative.joint.distr)

# Compute joint distribution distorted by the mutation sampler (MS).
#   Sampling chain length (lambda) is 5
#   Neighbors parameter implements MS's proposal distribution
#     (only considers states that differ by one variable from the current one)
#   Prototype states are 11111 and 00000
ms.distorted.joint.distr = joint.ms.poisson (
  j=normative.joint.distr,
  neighbors=neighbors.of.j (normative.joint.distr),
  lambda=5,
  prototypes=c ('11111','00000')
)

# Test Markov condition
cat ('Test Markov condition for MS joint:\n')
test.markov.condition (ms.distorted.joint.distr)
