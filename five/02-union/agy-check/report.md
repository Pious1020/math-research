# Conjecture 2 — Phase 1 Exact Enumeration Report ($n = 1 \dots 8$)

## Scope & Setup
- **Generator**: `/tmp/five-deps-20261219/nauty2_9_3/geng` (all unlabeled simple graphs for $n = 1 \dots 8$, totaling **13,598 graphs**).
- **Family $\mathcal{F}(G)$**: For $G = (V, E)$, let $N[v] = \{v\} \cup \{u \in V : uv \in E\}$. We form the set of all unions of closed neighborhoods including the empty union $\emptyset$:
  $$\mathcal{F}(G) = \left\{\bigcup_{v \in S} N[v] : S \subseteq V(G)\right\} \subseteq 2^{V(G)}.$$
- **Element frequency**: For $v \in V(G)$, $f_v(G) = \frac{|\{A \in \mathcal{F}(G) : v \in A\}|}{|\mathcal{F}(G)|}$.
- **Script & Data**:
  - [enumerate_closed_nb_unions.py](file:///Users/piousvir/Documents/math/five/02-union/agy-check/enumerate_closed_nb_unions.py)
  - [results.json](file:///Users/piousvir/Documents/math/five/02-union/agy-check/results.json)

---

## Independent Verification Summary

Every count and family calculation passed all cross-checks (total runtime: **1.805 s**):

1. **Graph counts & graph6 decoding**:
   - Exact match to OEIS A000088 (`1, 2, 4, 11, 34, 156, 1044, 12346`) and `geng -u`.
   - Edge-count histograms matched `geng -u -v n` for every $n = 1 \dots 8$.
   - Connected graph counts (`1, 1, 2, 6, 21, 112, 853, 11117`) matched `geng -u -c n`.
   - No-isolated-vertex graph counts (`0, 1, 2, 7, 23, 122, 888, 11302`) matched `geng -u -d1 n` (with 0 for $n=1$).
2. **Second-method verification of $\mathcal{F}(G)$ and vertex frequencies**:
   - **Method 1**: Bitmask subset-union DP over all $2^n$ subsets $S \subseteq V$.
   - **Method 2**: Independent `frozenset` generator-BFS closure from edge lists (no bitmasks).
   - **Pairwise closure check**: Explicitly verified $(A \cup B) \in \mathcal{F}(G)$ for all pairs $A, B \in \mathcal{F}(G)$ across all 13,598 graphs.
   - Exact match on $|\mathcal{F}(G)|$, family membership, and all per-vertex counts across all 13,598 graphs.
3. **Brute-force labeled-graph cross-check ($n = 1 \dots 5$)**:
   - Enumerated all $2^{\binom{n}{2}}$ labeled graphs ($1, 2, 8, 64, 1024$) independently in Python without `geng`; verified identical sets of distinct `max_freq`, `min_freq`, equality occurrence, and `no_isolated & distinct_closed_nb` minimum `max_freq`.

---

## Overall Findings ($n = 1 \dots 8$)

| Graph Class | Count | Worst `max_freq` | Min Single-Element Freq | `max_freq == 1/2` Cases | `max_freq < 1/2` |
|---|---:|---:|---:|---:|---:|
| All graphs | 13,598 | `1/2` (66 graphs) | `1/2` (10,283 graphs) | 66 | 0 |
| Connected | 12,113 | `1/2` (8 graphs) | `1/2` (8,799 graphs) | 8 | 0 |
| No isolated vertices | 12,345 | `1/2` (21 graphs) | `1/2` (9,030 graphs) | 21 | 0 |
| Distinct $N[v]$ | 8,738 | `1/2` (8 graphs) | `1/2` (6,263 graphs) | 8 | 0 |
| Connected + Distinct $N[v]$ | 8,026 | `1/2` (1 graph: $K_1$) | `1/2` (5,552 graphs) | 1 | 0 |
| No isolated + Distinct $N[v]$ | 8,046 | `29/46` ($\approx 0.630435$, 1 graph: $C_8$) | `1/2` (5,571 graphs) | 0 | 0 |

### Key Highlights
- **No counterexamples & minimum single-element frequency is `1/2`**: Across all 13,598 graphs (and all 104,028 vertex-graph pairs), **every single vertex** in every graph has frequency $f_v(G) \ge 1/2$ in $\mathcal{F}(G)$.
  - `min_single_element_freq = 1/2` (achieved in 10,283 of 13,598 graphs overall; 5,571 of 8,046 graphs with no isolated vertices and distinct closed neighborhoods).
  - The next smallest single-element frequency observed anywhere is `17/33` ($\approx 0.515152$).

---

## Cases of Equality (`max_freq == 1/2`)

- **Total equality cases**: **66 graphs** across $n = 1 \dots 8$.
  - Counts by $n$: `n=1: 1, n=2: 2, n=3: 3, n=4: 5, n=5: 7, n=6: 11, n=7: 15, n=8: 22` (the integer partition function $p(n)$).
- **Exact structural characterization (verified on all 13,598 graphs)**:
  - $\max_{v \in V} f_v(G) = 1/2$ **if and only if** $G$ is a **disjoint union of cliques** ($K_{a_1} \sqcup \dots \sqcup K_{a_k}$), in which case $|\mathcal{F}(G)| = 2^k$ and every vertex has frequency $1/2$.
- **Equality under structural restrictions**:
  - **No isolated vertices**: 21 graphs (disjoint unions of cliques with all parts $\ge 2$).
  - **Distinct closed neighborhoods**: 8 graphs (the edgeless graphs $\overline{K_n}$, one per $n = 1 \dots 8$).
  - **Connected**: 8 graphs (the complete graphs $K_n$, one per $n = 1 \dots 8$).
  - **Connected + distinct closed neighborhoods**: 1 graph ($K_1$ at $n=1$).
  - **No isolated vertices + distinct closed neighborhoods**: **0 graphs**.

---

## Per-$n$ Summary & Minimal `max_freq` Examples (No Isolated Vertices & Distinct Closed Neighborhoods)

| $n$ | All Graphs | Eq (`1/2`) | No-Iso & Distinct $N[v]$ | Worst `max_freq` (No-Iso & Distinct $N[v]$) | Min Single Freq | Minimal `max_freq` Examples (No-Iso & Distinct $N[v]$) |
|---:|---:|---:|---:|---:|---:|---|
| 1 | 1 | 1 | 0 | — | `1/2` | *(none)* |
| 2 | 2 | 2 | 0 | — | `1/2` | *(none)* |
| 3 | 4 | 3 | 1 | `3/4` (0.750000) | `1/2` | $P_3$ (`BW`, $m=2$, $|\mathcal{F}|=4$, freqs `[1/2, 1/2, 3/4]`) |
| 4 | 11 | 5 | 3 | `2/3` (0.666667) | `1/2` | $P_4$ (`CU`, $m=3$, $|\mathcal{F}|=6$, freqs `[1/2, 1/2, 2/3, 2/3]`); $C_4$ (`C]`, $m=4$, $|\mathcal{F}|=6$, freqs `[2/3, 2/3, 2/3, 2/3]`) |
| 5 | 34 | 7 | 11 | `2/3` (0.666667) | `1/2` | $C_5$ (`DUW`, $m=5$, $|\mathcal{F}|=12$, all freqs `2/3`) |
| 6 | 156 | 11 | 62 | `13/20` (0.650000) | `1/2` | $C_6$ (`EEh_`, $m=6$, $|\mathcal{F}|=20$, all freqs `13/20`) |
| 7 | 1,044 | 15 | 510 | `19/30` (0.633333) | `1/2` | $C_7$ (``FCp`_``, $m=7$, $|\mathcal{F}|=30$, all freqs `19/30`) |
| 8 | 12,346 | 22 | 7,459 | `29/46` (0.630435) | `1/2` | $C_8$ (``G?qa`_``, $m=8$, $|\mathcal{F}|=46$, all freqs `29/46`) |

Across all 8,046 graphs with no isolated vertices and distinct closed neighborhoods ($n = 1 \dots 8$), the **only** graphs with $\max_v f_v(G) < 2/3$ are the cycles $C_8$ (`29/46`), $C_7$ (`19/30`), and $C_6$ (`13/20`).

---

## Frequency Distributions ($n = 1 \dots 8$)

### `max_freq` Distribution (Lowest 12 Values)

| `max_freq` | Decimal | All Graphs (13,598) | No-Iso & Distinct $N[v]$ (8,046) |
|---:|---:|---:|---:|
| `1/2` | 0.500000 | 66 | 0 |
| `29/46` | 0.630435 | 1 | 1 |
| `19/30` | 0.633333 | 3 | 1 |
| `13/20` | 0.650000 | 10 | 1 |
| `2/3` | 0.666667 | 168 | 8 |
| `23/34` | 0.676471 | 1 | 1 |
| `15/22` | 0.681818 | 13 | 4 |
| `11/16` | 0.687500 | 30 | 4 |
| `29/42` | 0.690476 | 1 | 1 |
| `9/13` | 0.692308 | 16 | 5 |
| `25/36` | 0.694444 | 3 | 3 |
| `7/10` | 0.700000 | 84 | 10 |

- Distinct `max_freq` values observed: **121** (all graphs), **120** (no isolated vertices & distinct closed neighborhoods); largest observed `max_freq` is `127/128` (`0.9921875`).

### `min_freq` Distribution (Lowest 10 Values)

| `min_freq` | Decimal | All Graphs (13,598) | No-Iso & Distinct $N[v]$ (8,046) |
|---:|---:|---:|---:|
| `1/2` | 0.500000 | 10,283 | 5,571 |
| `17/33` | 0.515152 | 1 | 1 |
| `19/36` | 0.527778 | 3 | 3 |
| `9/17` | 0.529412 | 7 | 5 |
| `17/32` | 0.531250 | 2 | 2 |
| `15/28` | 0.535714 | 12 | 12 |
| `7/13` | 0.538462 | 15 | 15 |
| `13/24` | 0.541667 | 23 | 23 |
| `6/11` | 0.545455 | 40 | 40 |
| `11/20` | 0.550000 | 79 | 64 |

*(Full distributions for `max_freq`, `min_freq`, per-$n$ breakdowns, and serialized graph examples are stored in [results.json](file:///Users/piousvir/Documents/math/five/02-union/agy-check/results.json).)*
