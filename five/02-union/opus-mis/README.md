# Conjecture 2, maximal-independent-set reading: Phase 1

**Family.** F(G) is the set of unions of nonempty subcollections of MIS(G), the maximal independent sets of G. Two counts are kept apart:
- **noE**: F alone. The empty set is not a member, because no empty union is allowed.
- **withE**: F ∪ {∅}, with denominator |F|+1. This is the stricter count: the numerator is the same and the denominator is one larger.

Claim being tested: some vertex lies in at least 1/2 of the members.

**Contrast: all independent sets as generators.** Every singleton is independent, so the generated family is the whole power set 2^V, with or without ∅, for every graph. Each vertex has frequency 2^(n-1). The ratio is exactly 1/2 (withE) or 2^(n-1)/(2^n-1) (noE). This case is trivially true and says nothing about the graph. A brute-force check over all graphs with n ≤ 8 confirms it (`allIS_unexpected` = 0). Almost every generator is redundant: 286,080 extra generators beyond the n singletons, summed over all graphs with n = 8.

## Files
- `mis_union.py`: exhaustive run over n = 1..8 with geng, structured families for n = 9..16, random G(n,p) for n = 9..16, and a hill-climb minimising the withE ratio. Output: `results.log` (one process, 420 s).
- `hyp_maxinc.py`: stress test of patterns seen up to n = 8. Output: `hyp_maxinc.log` (140 s).

## Results (computed)
1. **No failure under either count.** There is none among the 13,598 unlabeled graphs with n ≤ 8, the ~404k random graphs with n = 9..16, or about 770 hill-climb runs with n = 9..14. Caveat: Frankl's conjecture is reported in the literature as verified for every ground set of size ≤ 12, so n ≤ 12 is covered in advance (not re-checked here). Only the samples with n ≥ 13 are new evidence, and they are weak evidence.
2. **Tight cases (withE ratio exactly 1/2).** For n ≤ 8 there are exactly p(n) of them: 1, 2, 3, 5, 7, 11, 15, 22. These are the complete multipartite graphs, where the MIS partition V, F has 2^k − 1 members, and each vertex is in 2^(k−1) of them. In the samples, tight was equivalent to "MIS partition V" every time (0 mismatches in 101k graphs). Under noE nothing is tight: the minimum is 2^(k−1)/(2^k−1) > 1/2.
3. **Closest non-tight cases have equal frequencies at every vertex.** At n = 8 the worst is GQhTQg, the 3-cube Q3 (= K_{4,4} minus a perfect matching): 16 MIS, |F| = 225 = 15², every vertex has frequency 120, withE 120/226 = 0.531. The hill-climb finds HKXccdk at n = 9 (same numbers: 16 MIS, |F| = 225, every f = 120) and IQhQlQhT_ at n = 10 (4-regular, 25 MIS, |F| = 961 = 31², every f = 496 = 16·31, withE 0.5156). These match the numbers for K_k+K_k, (2^k−1)² and 2^(k−1)(2^k−1), which go to 1/2 from above as k grows. Asymptotic bottleneck candidate: frequency-uniform families with |F| = (2^k−1)². Above n = 10 the hill-climb only reached 0.52–0.55, which looks like a search limit. The structured families (paths, cycles, wheels, crowns, co-cycles) sit at 0.59–0.78.
4. **Generator redundancy is zero.** No MIS is the union of other MIS (if B ⊆ A with B maximal, then B = A). This was checked on every graph with n ≤ 8. So the MIS are irreducible generators, which is the opposite of the all-independent-sets reading.
5. **Several abundant vertices.** For every graph with 2 ≤ n ≤ 8 at least 2 vertices are abundant (withE); the average is 6.4 at n = 8. In the random samples the second-largest frequency ratio was always ≥ 0.5.
6. **Patterns that fail.**
   - "Every min-degree vertex is abundant" fails at n = 7 (1 graph) and n = 8 (33 graphs).
   - "Some min-degree vertex is abundant" fails at n = 7 (1) and n = 8 (7).
   - "Frequency order agrees with MIS-incidence order" fails at n = 7 (12) and n = 8 (634).
   - "Some vertex of maximum MIS incidence is abundant" holds for all graphs with n ≤ 8 and for 101k random graphs, but the hill-climb found a counterexample at n = 12: `KvGm_Wlcec`k`. There, vertex 2 is the only vertex in 6 MIS, yet its frequency is 672/1403 = 0.479. The graph's own maximum is 0.563, so the conjecture still holds for it.
7. **Small MIS cover most graphs.** In 9,692 of the 12,346 graphs with n = 8, some MIS has size ≤ 2. For those, Frankl's known 1- and 2-set case gives an abundant vertex. The other 2,654 need some other argument.

## Proved here: join and disjoint union (holds for cographs only, not a general proof)
Let G1, G2 have disjoint vertex sets, with families F1, F2 and frequencies f1, f2.
- **Join G1∨G2.** MIS = MIS(G1) ⊔ MIS(G2). Members are X∪Y with X ∈ F1∪{∅}, Y ∈ F2∪{∅}, not both empty, so |F| = (|F1|+1)(|F2|+1) − 1. For x in G1, f(x) = f1(x)(|F2|+1). So the withE ratio of the join equals the larger of the two withE ratios.
- **Disjoint union G1+G2.** MIS = {A∪B}. F = {X∪Y : X ∈ F1, Y ∈ F2}: for "⊇", take the union of the pairs (A_i, B_1) and (A_1, B_j). So |F| = |F1||F2| and f(x) = f1(x)|F2|. The noE ratio equals the larger of the two noE ratios. If 2f1(x) ≥ |F1|+1, then 2f1(x)|F2| ≥ |F1||F2| + |F2| ≥ |F1||F2| + 1, so a withE-abundant vertex stays withE-abundant.
- K1 has withE ratio 1/2. By induction, **the withE claim (and so the noE claim) holds for every cograph**. Equality holds exactly for complete multipartite graphs: with an edge on both sides, the disjoint-union step is strict whenever |F2| > 1, and isolated vertices give |F|/(|F|+1). A minimal counterexample therefore has to be prime (not a join or disjoint union), and has to have n ≥ 13 if the cited n ≤ 12 Frankl verification holds.

No general proof yet.
