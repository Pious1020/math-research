# Conjecture 2, Phase 1: structural hypotheses (empirical only, no proofs)

Setup (as I read the task; no statement of Conjecture 2 was on disk): F(G) = { N[S] : S ⊆ V }, N[∅] = ∅,
as a set of **distinct** subsets, so |F| counts ∅. cnt(v) = #{A ∈ F : v ∈ A}. Only vertices in nonclique
components are judged. Clique components give exactly 1/2 trivially (F = {∅, K}).
F(G1 + G2) = F(G1) × F(G2), so the ratio cnt/|F| of a vertex is its ratio inside its own component.
If you count each S once (multiset), P(v ∈ N[S]) = 1 − 2^-(deg v + 1) > 1/2 for non-isolated v, which is trivial.
So the distinct-set family is the meaningful reading.

## Evidence (seed 1, one process, 330 s; see data/summary-seed1.json)
- 1,035,834 graphs: 1,034,151 random n = 11..20 from 13 generators (gnp sparse, trees, tree+edges, joins, ops with
  twins/pendants/universal, twin-heavy, blow-ups, split, threshold, bipartite, complete multipartite, structured,
  disjoint unions incl. clique components) plus 1,683 hill-climbs minimising min ratio. Exhaustive labelled n ≤ 6 also run
  (no vertex below 1/2; counts in summary json).
- 12,120,901 vertex instances in nonclique components: **0 below 1/2**, 3,965,422 exactly 1/2, 8,155,479 above.
- Hill-climb best at n = 11..16 is exactly 1/2 every time, never below.
- Engine self-tests pass: exact bitmask engine vs brute force (234 graphs), closed-twin invariance (60), disjoint product (40).

## Hypotheses
**H1 (main).** For v in a nonclique component: cnt(v)/|F| = 1/2 iff v is simplicial (N[v] is a clique); otherwise > 1/2.
Hence "< 1/2" never happens, and "= 1/2" happens exactly at simplicial vertices (leaves, clique-side vertices of split graphs, etc.).
- Feature-signature table: all 5 signatures seen for "= 1/2" have simp=1; all 6 seen for "> 1/2" have simp=0. Zero exceptions in 12.1M vertices.
- Independent re-check (analyze.py) on 41,434 logged graphs n ≥ 11 and 15,600 graphs n = 7..10: 0 violations.
- Simplicial vertex in a nonclique component is automatically strictly dominated (N[v] ⊊ N[w] for some neighbour w), but strict domination alone is not enough (dominated non-simplicial vertices are common and > 1/2).
- Examples: star K_{1,m}: |F| = 2^m, each leaf in exactly 2^{m-1}; P3 leaf: 2 of 4.

**H2 (tightness of "> 1/2").** Non-simplicial v: 2·cnt − |F| ≥ 2, and the value 2 is attained at every n = 11..20 (joins, blow-ups,
complete multipartite, and disconnected graphs with small |F|). In connected examples the ratio is 1/2 + 1/|F| with |F| = 2^{n-2}+2
(complete multipartite, n = 11..20: 258/514, 514/1026, … 131074/262146). So no uniform margin above 1/2 independent of n; margin → 0 like 2^{-(n-2)}.
- Adversarial hill-climb over non-simplicial vertices only (n = 11..15, 1093 runs): min gap 2 every time, never ≤ 0.

**H3 (twins).** Closed twins are inert: adding a closed twin leaves every ratio unchanged (tested 60/60; the family is the same set system lifted).
Open (false) twins are not inert and are the main source of small gaps in blow-ups.

**H4 (exact half forces even |F|).** Whenever a nonclique component has a simplicial vertex, |F| is even (no violation). Follows from H1.

## Refuted / negative
- **H5 (refuted).** Proof-lead "φ_v : A ↦ A ∪ N[v] maps {A ∈ F : v ∉ A} injectively into {A ∈ F : v ∈ A}, bijectively iff v simplicial."
  False: φ_v is non-injective in 21,745 of 53,468 (graph, vertex) pairs (n = 6..10), and not surjective for 8,568 of 20,516 simplicial pairs.
  A proof of H1 needs a different pairing (data/mechanism-H5.json).
- "Strictly dominated ⇒ exactly half": false.

## Suggested Phase 2 targets (not started)
1. Prove ≥ 1/2 for every vertex of a nonclique component.
2. Prove simplicial ⇒ exactly 1/2 and non-simplicial ⇒ > 1/2.
3. Understand the extremal gap family (complete multipartite) and whether 1/2 + 1/|F| is the smallest margin for non-simplicial vertices.
