# Results and verification

## Hypertournaments

**The six-vertex classification is complete for one forbidden type in arities three and four.** Ordinary amalgamation allows the two new points to coincide. In each negative case the witnesses prevent this identification and force a forbidden copy whenever the points are distinct.

* [Arity four](six/06-hypertournaments/six-four/proof.md) has 68 types. Eight have strong amalgamation and 60 fail ordinary amalgamation. [Replay log](six/06-hypertournaments/six-four/verify.log)
* [Arity three](six/06-hypertournaments/ternary/proof.md) has 1,512 types. One yields a bounded class. Among the other 1,511, exactly 263 have strong amalgamation and 1,248 fail ordinary amalgamation. [Replay log](six/06-hypertournaments/ternary/verify.log)
* [From 13 vertices onward](six/06-hypertournaments/quaternary/proof.md) the pair-cancelling criterion holds for a single forbidden type in both arities. The theorem also gives sufficient bounds for certain families of different sizes. [Integer checks](six/06-hypertournaments/quaternary/bounds.log) and [second evaluation](six/06-hypertournaments/quaternary/audit.log)
* [In every fixed arity](six/06-hypertournaments/proof.md) there is an asymptotic bound for exceptional single prohibitions.

The full homogeneous hypertournament conjecture remains unresolved here. The six-vertex count does not measure progress on the full conjecture. Sizes 7 through 12, unrestricted families, and higher arities still require new arguments. The finite checks support the proofs in these notes. They do not constitute a Lean formalization of the classification.

## Constants

* [Repeated squaring of permutations](constant/cycles/proof.md) gives a limiting probability $C=0.41126319228285537480\ldots$ that the number of distinct cycle lengths never decreases. The [integer enclosure](constant/cycles/integer_check.log) and [interval enclosure](constant/cycles/certify.log) certify the same 120 digits.
* [Real critical points of Gaussian random polynomials](constant/critical-points.md) give the limiting excess $K=0.29672856259278514733\ldots$ and a higher-order constant $L=-0.27848254635885230716\ldots$. See the [interval calculation](constant/certify.log) and [independent finite-degree check](constant/independent.md).

Numerical verification establishes the values. The [recognition searches](constant/cycles/recognize.log) cannot establish historical priority.

## Other proof notes

* **Projective cubes.** There are [counterexamples](six/03-cubes/one-residue/proof.md) in dimension five and every dimension at least seven. The [six-dimensional bound for unions of gcd classes](six/03-cubes/invariant/proof.md) holds for every cyclic group, with [exact finite checks](six/03-cubes/invariant/verify.log). The [arbitrary-set case](six/03-cubes/six.md) remains open in general.
* **Graph orientations.** The [diameter-three threshold](six/01-orient/induction/proof.md) holds for all orders at least seven. There are [diameter-four bounds](six/01-orient/four/large.md) from order 512 and a [linear range](six/01-orient/general/linear.md) for larger diameters. The entire range of orders for larger diameters is unresolved here.
* **Consecutive divisor sums.** There are [explicit solutions](six/05-shift/multiperfect/proof.md) for multipliers 1 through 10 at shift one. The [fixed-factor construction](six/05-shift/proof.md) gives a conditional infinitude argument. Infinitude for general fixed shifts and multipliers remains open here.
* **Partitions and random graphs.** See the [classification of small counts of 3-good partitions](six/02-partition/classification.md) and the [estimates for the Lovász number of random circulants](six/04-theta/proof.md).

The first five investigations have separate proof notes for [Brouwer](five/01-brouwer/proof.md), [graph-generated union-closed families](five/02-union/proof.md), [Graham's finite range](five/03-graham/proof.md), [Casas–Alvero in degree twelve](five/04-casas/proof.md) and [Sendov in degree nine](five/05-sendov/proof.md). These include work on already established results. The individual notes distinguish previously known results, computer-assisted arguments, and formal verification.
