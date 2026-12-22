# Brouwer conjecture — Phase 1 numerical search (opus-degree)

Objective: f_k(G) = S_k(G) − m − k(k+1)/2, where S_k is the sum of the k largest Laplacian
eigenvalues. Brouwer says f_k ≤ 0. Search class: **non-split degree sequences** (Hammer–Simeone
test fails, so no realization is split or threshold), with **G and its complement both connected**.
n = 11..16, all k = 1..n−1.

## Files
- `search.py`: simulated annealing per (n, target k). Moves: 85% degree-preserving double-edge
  switch, 15% edge toggle (accepted only if the sequence stays non-split). Uses a tabu list keyed
  on spectral signatures, then a tabu best-of-40-neighbour phase. Every evaluated graph and its
  complement update a best-per-k archive. This uses the duality f_k(co-G) = f_{n−1−k}(G), and
  the class is closed under complement. Seeds: half perturbed complete split graphs
  K_k ∨ (n−k)K_1 (these give f_k = 0 for all n), half random.
- `verify.py`: rebuilds each witness from its exact edge list and rechecks the constraints. It
  takes the integer Laplacian characteristic polynomial (sympy), factors it over Q, and isolates
  every root in a rational interval of width ≤ 1e−15, which gives rigorous bounds on gap_k = −f_k.
- `family.py`: the explicit family F(n,k) read off the optima. It checks the family against the
  search results and gives the asymptotics.
- `results/witnesses.json`: best graph for every (n,k): edges, graph6, degrees, spectrum, all f_k.
  It also holds the top 8 spectrally distinct near-best graphs per (n,k) as graph6.
- `results/certified.json`, `results/analysis_table.md`: certified gaps and structure stats.
- `results/family_check.md`, `results/search_log.txt`.

Run: seed 20261219, 500 s single process (~70–100 s per n, about 40 restarts per target k).
The n=11 optimum equals the one from a separate 10 s test run, so the result looks stable.

## Results
- **No counterexample.** Every best witness is **certified strictly** below the Brouwer bound
  with rational interval arithmetic. All witnesses meet the constraints: non-split, G and
  complement connected.
- Best certified gap_k = m + k(k+1)/2 − S_k:

| n | k=1 | k=2 | k=3 | k=4 | k=5 | k=6 | k=7 |
|---|---|---|---|---|---|---|---|
| 11 | 1.96399 | 0.66367 | 0.67836 | 0.69735 | 0.72379 | | |
| 12 | 1.97202 | 0.65588 | 0.66726 | 0.68141 | 0.70014 | 0.70014 | |
| 13 | 1.97763 | 0.64952 | 0.65858 | 0.66954 | 0.68349 | 0.70209 | |
| 14 | 1.98172 | 0.64422 | 0.65161 | 0.66034 | 0.67114 | 0.68499 | 0.68499 |
| 15 | 1.98477 | 0.63974 | 0.64588 | 0.65300 | 0.66159 | 0.67231 | 0.68611 |
| 16 | 1.98712 | 0.63590 | 0.64108 | 0.64699 | 0.65400 | 0.66253 | 0.67321 |

  (k ≥ n/2 follows by duality: gap_k = gap_{n−1−k}. k = n−1 has gap n−1 because co-G must be
  connected.)

## The extremal family (matches the search to 5e−11 for all 11≤n≤16, 2≤k≤(n−1)/2)
F(n,k): a clique of hubs h_1..h_{k−1}; a pendant vertex p ~ h_1; a vertex a ~ h_2..h_{k−1}, b, c
(a ≁ h_1); and b, c, w_1..w_{n−k−3} each joined to every hub. There are no other edges.
- Degree sequence: (n−2)^{k−1}, k^3, (k−1)^{n−k−3}, 1. The single non-split obstruction is
  the induced C4 b–a–c–h_1. There is no 2K2 or C5.
- Read F(n,k) as "complete split graph (an equality case) plus the smallest change that breaks
  splitness and connects the complement": one hub becomes vertex a with a C4 defect, and one
  independent vertex becomes a pendant.
- For k > (n−1)/2 the optimum is the complement of F(n, n−1−k).

## Spectral patterns
- The spectrum is mostly integral. For k≥3 the Laplacian characteristic polynomial of F(n,k)
  is x (x−n)^{k−3} (x−k) (x−(k−1))^{n−k−4} q_5(x), where q_5 is an irreducible quintic
  (checked n=11..16). For k=2 it is x (x−2) (x−1)^{n−5} q_3(x).
  - For k=2 the factor is exactly q_3 = x³ − (n+3)x² + (4n−2)x − 2n (checked n = 11..16, 20, 30).
    So **gap_2 = its smallest root**, which decreases towards **2 − √2 ≈ 0.585786** from above.
  - For k≥3 the quintic's two top roots split around n (n±0.1..0.2) and fill the top-k
    window with the n's. gap_k = (r_1 + r_2) − (k−1) − [constant], where r_1 ≈ 1 and
    r_2 ≈ k − 1.34 are its two smallest roots.
- Asymptotics: gap_k(F(n,k)) → 2 − √2 for every fixed k. At n=1500 the gap is 0.58626 for
  k = 3, 5 and 10. For k = n/2 − 1 it falls more slowly (0.5929 at n=200). **In this class the
  observed gap does not go to 0. It seems to level off near 2−√2.** Threshold and split graphs
  can reach 0. Removing them leaves a margin of about 0.59.
- For fixed n, gap_k is **smallest at k=2 (and n−3)**, a case that is already proved. It
  rises towards the middle k. The open middle cases have a little more room (0.67–0.72).
- k=1 optimum: a tree with degrees (n−3, 2, 2, 1, …). Its gap rises towards 2.
- The runners-up for k≥3 lie within about 0.002 of the best. They are near-variants (edge
  counts m−1..m−3) of the same hub structure. For k=2 the next spectrally distinct graph is
  at 0.757, a clear gap.
- The mu_k − mu_{k+1} gap is large in every optimum: the top-k window ends just above a
  cluster of small eigenvalues.

## Caveats
- This is a heuristic search, not exhaustive. Other structures could beat F(n,k) for larger
  restart counts. The certification covers only the witnesses' gaps, not optimality.
- 2 − √2 is an observed limit for one family only. It is not a proved lower bound for the class.
