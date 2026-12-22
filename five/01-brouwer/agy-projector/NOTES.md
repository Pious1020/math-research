# Phase 1 Alternating-Projector Search — Brouwer's Laplacian Sum Conjecture (`n = 11..16`)

## Summary

- **Conjecture tested**: $\Delta_k(G) := \sum_{i=1}^k \mu_i(G) - \left(m + \binom{k+1}{2}\right) \le 0$ for simple graphs on $n$ vertices ($m = |E|$).
- **Result**: **No counterexample found** (`max Delta_k = 0.0` across all 30 independent $(n,k)$ pairs, covering all $k = 2..n-2$ via exact complement duality $\Delta_{n-1-k}(\bar{G}) = \Delta_k(G)$).
- **Seed**: `20261219` (master RNG; per-pair derived seeds recorded in `summary.csv` and `results.json`).
- **Compute**: Single Python 3.13.7 process, single-thread BLAS (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`), NumPy `2.4.6`, SciPy `1.18.0`.
- **Runtime & volume**: `292.76 s` (`4.88 min`), `3,414,232` graph evaluations, `796,224` alternating-projector trajectories.
- **Independent verification** (`verify_and_analyze.py`, `scipy.linalg.eigh` `driver='evr'`): `1,410` saved witnesses verified (g6/edges/hexmask agreement, exact $\Delta_k$, complement duality, variational identity, exhaustive 4-vertex $P_4/C_4/2K_2$ scan, explicit split partition). Max errors: `delta=5.57e-13`, `duality=1.14e-13`, `variational=1.26e-13`.

## Exact Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 /Users/piousvir/Documents/math/five/01-brouwer/agy-projector/search.py \
  --seed 20261219 --seconds-per-pair 9.0 \
  --out-dir /Users/piousvir/Documents/math/five/01-brouwer/agy-projector
```

## Methodological Notes

1. **Variational reformulation**: $S_k(G) - m = \max_{P^2=P=P^T,\,\operatorname{rank}(P)=k} \sum_{\{u,v\}\in E} (\|p_u - p_v\|_2^2 - 1)$ with $p_u = Pe_u$. Each alternating step computes a top-$k$ eigenspace projector $P = U_k U_k^T$ of $L(G)$ and updates $E \leftarrow \{\{u,v\} : \|p_u - p_v\|_2^2 > 1\}$.
2. **Perturbations and tie-breaking**:
   - *Degenerate eigenspaces*: when $|\mu_k - \mu_{k+1}| \le 10^{-8}$, sample a Haar-random subspace of the tied eigenspace.
   - *Distance ties*: handle $|d_{uv}^2 - 1| \le \tau$ with `random`, `strict_gt`, and `flip_prev` modes, plus wider tolerance $\tau \in \{10^{-6}, 0.02, 0.08, 0.2\}$ during polishing.
   - *Noise*: periodic additive noise on $d_{uv}^2$ and Laplacian-like symmetric perturbations $L + \varepsilon Z$ (objective always evaluated on the exact unperturbed $L$).
3. **Nonthreshold & non-split exploration**:
   - Diverse starts: Haar-random projectors orthogonal to $\mathbf{1}$, clustered point clouds, two-shell embeddings, perturbed $K_k \vee \overline{K}_{n-k}$ projectors, Erdős–Rényi $G(n,p)$, nonthreshold/perturbed split graphs, block graphs, perturbed bipartite graphs, circulants, and perturbed threshold graphs.
   - Trajectory logging records every intermediate graph (not just fixed points), plus `force_nonthreshold` runs that flip minimum-margin pair(s) when thresholding yields a threshold graph.
   - Neighborhood & annealing stages: exhaustive 1-edge flip neighborhoods, tie-perturbation restarts around best witnesses, free simulated annealing (`sa_free`), nonthreshold-biased SA (`sa_nt`), and non-split-biased SA (`sa_ns`) followed by 1-flip steepest ascent and alternating-projector polishing.
4. **Alternating-projector dynamics** (across all 30 pairs):
   - Exits: `794,993` fixed points (`99.8%`), `1,231` cycles (`0.2%`), `0` max-step exits (`0.0%`).
   - Degenerate eigenspace hits ($|\mu_k - \mu_{k+1}| \le 10^-8$): `136,792`.
   - Distance-tie hits ($|d_{uv}^2 - 1| \le 10^-8$): `18,482`.
   - Mean fraction of alternating-projector runs whose best trajectory state was nonthreshold: `0.698` (elevated by `force_nonthreshold` and nonthreshold-seeded runs).
5. **Known deduplication caveat**: The backtracking isomorphism test in `search.py` caps search at `max_nodes=20000` and conservatively returns `False` on timeout. Graphs with many twin vertices (e.g., $(K_2 \vee \overline{K}_{n-2}) - 2K_2$ with $n-4$ degree-2 twins) therefore appear multiple times as relabelings in `results.json`. Distinctness counts below report unique `(m, degree_sequence)` signatures; full edge lists/graph6 strings for one verified representative per class are in `witnesses_exact.json`.
6. **Exact symmetry checks used**: Complement duality $\Delta_{n-1-k}(\bar{G}) = \Delta_k(G)$ reduces $k \in \{2,\dots,n-2\}$ to the 30 independent pairs $k \in \{2,\dots,\lfloor(n-1)/2\rfloor\}$ (verified empirically on every winner to `< 1.2e-13`).

## Results Table (`n = 11..16`, `k = 2..floor((n-1)/2)`)

| $n$ | $k$ | Dual $n-1-k$ | Evals | Alt runs | Best $\Delta_k$ | Best nonthreshold $\Delta_k$ | Best nonthreshold `g6` | Best non-split $\Delta_k$ | Best non-split `g6` |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| 11 | 2 | 8 | 47,275 | 11,980 | `+0.000000000` | `-0.002745578` | `J??????}~|_` | `-0.663668039` | `JFC?ggOC?_?` |
| 11 | 3 | 7 | 106,141 | 31,332 | `+0.000000000` | `-0.002745578` | `JC??E{@~sA_` | `-0.673423487` | `JOA??B~?J~_` |
| 11 | 4 | 6 | 119,211 | 35,065 | `+0.000000000` | `-0.002745578` | `JEDO__OV^z_` | `-0.686017055` | `J???Nz~~wF_` |
| 11 | 5 | 5 | 108,417 | 31,872 | `+0.000000000` | `-0.002745578` | `JF|wv|~C?A?` | `-0.702929456` | `Jy~Z^|LRQY?` |
| 12 | 2 | 9 | 43,884 | 10,284 | `+0.000000000` | `-0.002001001` | `K}bEE@?oE?W?` | `-0.655881923` | `K?BgGgC@?g?_` |
| 12 | 3 | 8 | 124,104 | 33,155 | `+0.000000000` | `-0.002001001` | `K_{COOGACO^z` | `-0.663668039` | `Ki^MQPGQAOH?` |
| 12 | 4 | 7 | 132,916 | 36,347 | `+0.000000000` | `-0.002001001` | `K_oGOO?z{Oz~` | `-0.673423487` | `KP??F{@~}~_J` |
| 12 | 5 | 6 | 133,106 | 36,646 | `-0.000000000` | `-0.002001001` | `KAPMw?A~gCz~` | `-0.686017055` | `K}rEBR?~~~wB` |
| 13 | 2 | 10 | 44,441 | 10,186 | `-0.000000000` | `-0.001503143` | `LyrEEB?oE?O?o?` | `-0.649520087` | `LdiCCA?_C?O?_?` |
| 13 | 3 | 9 | 117,429 | 28,754 | `+0.000000000` | `-0.001503143` | `L~RbF@_WF?K?G?` | `-0.655881923` | `LhGd@?_~x?cAGC` |
| 13 | 4 | 8 | 133,610 | 33,956 | `-0.000000000` | `-0.001503143` | `L~^wHGcL@gC?L?` | `-0.663668039` | `L~\rb`o[B_M?s@` |
| 13 | 5 | 7 | 138,679 | 34,934 | `+0.000000000` | `-0.001503143` | `L|~nxAgIDO@?I?` | `-0.673423487` | `L~}|p}wmDoV?m?` |
| 13 | 6 | 6 | 141,593 | 35,270 | `-0.000000000` | `-0.001503143` | `LT?ODgp?Dj^|~^` | `-0.686017055` | `LOAdDK?@DMSXhr` |
| 14 | 2 | 11 | 43,005 | 8,942 | `+0.000000000` | `-0.001157687` | `MtidDA_gD?S?g?G??` | `-0.644222584` | `Msa?KA?_c?O?_?_??` |
| 14 | 3 | 10 | 116,573 | 26,017 | `-0.000000000` | `-0.001157687` | `M?{??????O^~??~v_` | `-0.649520087` | `M??CGB|~w@_E?K?K?` |
| 14 | 4 | 9 | 140,345 | 33,128 | `+0.000000000` | `-0.001157687` | `MxW_@@_WF?C?~nW?_` | `-0.655881923` | `M~zfFB_WF?{Aw?w??` |
| 14 | 5 | 8 | 137,164 | 32,112 | `-0.000000000` | `-0.001157687` | `M?OAV~n??AGKz~?W_` | `-0.663668039` | `M~nvfbo{F_^?}?{??` |
| 14 | 6 | 7 | 132,079 | 31,975 | `+0.000000000` | `-0.001157687` | `MEVWiwSDOG^~@?V|?` | `-0.673423487` | `M~~~urw}Vo^G}?}??` |
| 15 | 2 | 12 | 41,015 | 7,439 | `+0.000000000` | `-0.000910492` | `NmbEEB?oE?W?o?o?W??` | `-0.639741828` | `NsaCAA@_C?O?_?_?O??` |
| 15 | 3 | 11 | 130,404 | 27,325 | `+0.000000000` | `-0.000910492` | `N??????no???~~??^~W` | `-0.644222584` | `N?@~wKE@_K?o`_`_?o?` |
| 15 | 4 | 10 | 135,120 | 30,913 | `+0.000000000` | `-0.000910492` | `N~Ko`_o[F_C?K?K?E??` | `-0.649520087` | `N?@????~wG_A?C}~~~w` |
| 15 | 5 | 9 | 143,627 | 31,454 | `+0.000000000` | `-0.000910492` | `N~~VfbO{FcG?{?{?O??` | `-0.655881923` | `N~~rffo{Fc]?{?{?]??` |
| 15 | 6 | 8 | 148,765 | 31,025 | `+0.000000000` | `-0.000910492` | `NCeOCb|cN~rl?G_IRL_` | `-0.663668039` | `NP?FwCA~}~~~?f?f^~w` |
| 15 | 7 | 7 | 151,968 | 32,544 | `+0.000000000` | `-0.000910492` | `N~{ffvpgFr^^kPg?O??` | `-0.673423487` | `N??FwDG~~~_R~~~~~~w` |
| 16 | 2 | 13 | 41,429 | 6,962 | `+0.000000000` | `-0.000728958` | `O|IdCA_gD?S?g?g?S?D??` | `-0.635901774` | `OXG`@?_G@?C?G?G?G_@??` |
| 16 | 3 | 12 | 128,729 | 25,007 | `-0.000000000` | `-0.000728958` | `Ow|h@OgI@OD?I?I?D?@O?` | `-0.639741828` | `O]{hPOgI@OD?I?I?D?@O?` |
| 16 | 4 | 11 | 110,927 | 20,935 | `+0.000000000` | `-0.000728958` | `O|yfFA_wFE[?G?w?O?F??` | `-0.644222584` | `O???????F~~~_H~~_@g?Y` |
| 16 | 5 | 10 | 124,125 | 23,055 | `+0.000000000` | `-0.000728958` | `O~???A????^~~~??_?_?K` | `-0.649520087` | `O??????_V~?@~~~~~~w?V` |
| 16 | 6 | 9 | 138,484 | 25,616 | `+0.000000000` | `-0.000728958` | `OOkN|UjIxVT\A?A_@O?U?` | `-0.655881923` | `O~~~vrw}Fo^?}?^G^?Fo?` |
| 16 | 7 | 8 | 159,667 | 31,994 | `-0.000000000` | `-0.000728958` | `O~~~~~}ACwR?e?e?R??_?` | `-0.663668039` | `OW???B~~~~_F?M~~~~}~~` |

## Observed Structure of Near-Extremal Nonthreshold and Non-Split Witnesses

1. **Tightest nonthreshold witnesses (all 30 pairs)**: Every best nonthreshold witness found is a **nonthreshold split graph** with `P4 = 1, C4 = 0, 2K2 = 0`, and is a **strict fixed point** of the alternating top-$k$ eigenspace projector (`min_{e in E} d^2 > 1.07`, `max_{e notin E} d^2 < 0.93`, zero ties, `eigengap_k >= 2`). Structurally, all 30 verified representatives decompose as a 4-vertex path $l_0 - h_0 - h_1 - l_1$ plus $n-4$ vertices completely joined to $\{h_0, h_1\}$ and non-adjacent to $\{l_0, l_1\}$, carrying a tight threshold graph $H$ (satisfying $\Delta_{k-2}(H) = 0$) on those $n-4$ vertices. For a fixed $n$, all searched $k$ achieve the exact same value:
   - `n=11`: `Delta_k = -0.002745577658` (base $k=2$ witness: $m=17$, deg `[9, 9, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.108465`, `max_ne=0.891535`, `g6=J??????}~|_`).
   - `n=12`: `Delta_k = -0.002001000841` (base $k=2$ witness: $m=19$, deg `[10, 10, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.098058`, `max_ne=0.901942`, `g6=K}bEE@?oE?W?`).
   - `n=13`: `Delta_k = -0.001503143055` (base $k=2$ witness: $m=21$, deg `[11, 11, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.089443`, `max_ne=0.910557`, `g6=LyrEEB?oE?O?o?`).
   - `n=14`: `Delta_k = -0.001157686602` (base $k=2$ witness: $m=23$, deg `[12, 12, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.082199`, `max_ne=0.917801`, `g6=MtidDA_gD?S?g?G??`).
   - `n=15`: `Delta_k = -0.000910491685` (base $k=2$ witness: $m=25$, deg `[13, 13, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.076029`, `max_ne=0.923971`, `g6=NmbEEB?oE?W?o?o?W??`).
   - `n=16`: `Delta_k = -0.000728957859` (base $k=2$ witness: $m=27$, deg `[14, 14, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]`, `min_e=1.070711`, `max_ne=0.929289`, `g6=O|IdCA_gD?S?g?g?S?D??`).
2. **Tightest non-split witnesses (all 30 pairs)**: Every best non-split witness has either `(P4 > 0, C4 = 1, 2K2 = 0)` or (for the complement at self-dual pairs `(11,5)` and `(13,6)`) `(P4 > 0, C4 = 0, 2K2 = 1)`. Unlike the nonthreshold split family, **none** of these non-split witnesses is a fixed point of the alternating projector: each has exactly 1 edge/non-edge violating the $d^2 > 1$ threshold (`max_ne ~ 1.52..1.55` for the $C_4$ family; `min_e ~ 0.46` for the $2K_2$ complement), so one greedy projector step snaps it back to a threshold graph. The best value depends strictly on $n - k$ (consistent with universal-vertex join invariance $\Delta_k(G \vee K_1) = \Delta_{k-1}(G)$):
   - `n-k=6`: `Delta_k = -0.702929455637` (example `(n=11, k=5)`, $m=35$, `g6=Jy~Z^|LRQY?`).
   - `n-k=7`: `Delta_k = -0.686017054597` (example `(n=11, k=4)`, $m=28$, `g6=J???Nz~~wF_`).
   - `n-k=8`: `Delta_k = -0.673423486687` (example `(n=11, k=3)`, $m=20$, `g6=JOA??B~?J~_`).
   - `n-k=9`: `Delta_k = -0.663668039130` (example `(n=11, k=2)`, $m=11$, `g6=JFC?ggOC?_?`).
   - `n-k=10`: `Delta_k = -0.655881922663` (example `(n=12, k=2)`, $m=12$, `g6=K?BgGgC@?g?_`).
   - `n-k=11`: `Delta_k = -0.649520086521` (example `(n=13, k=2)`, $m=13$, `g6=LdiCCA?_C?O?_?`).
   - `n-k=12`: `Delta_k = -0.644222583550` (example `(n=14, k=2)`, $m=14$, `g6=Msa?KA?_c?O?_?_??`).
   - `n-k=13`: `Delta_k = -0.639741828184` (example `(n=15, k=2)`, $m=15$, `g6=NsaCAA@_C?O?_?_?O??`).
   - `n-k=14`: `Delta_k = -0.635901773770` (example `(n=16, k=2)`, $m=16$, `g6=OXG`@?_G@?C?G?G?G_@??`).

## Files Produced

- `search.py`: self-contained single-process search implementation.
- `verify_and_analyze.py`: independent verifier (`scipy.linalg.eigh` `evr`, exhaustive $P_4/C_4/2K_2$ scan, explicit split partition, projector fixed-point diagnostics).
- `run.log`: full stdout log of the search run.
- `summary.csv`: one row per searched $(n, k)$ pair with timings, diagnostics, best overall / nonthreshold / non-split values, and `graph6` identifiers.
- `results.json`: complete output including metadata, summary, and full top witness lists with edge lists and forbidden-induced-subgraph annotations.
- `verified_analysis.json`: independent verifier output with projector distance margins and exact `(P4, C4, 2K2)` counts.
- `witnesses_exact.json`: compact verified representative witness per $(n, k)$ pair (overall, nonthreshold, non-split) with exact edge lists, `g6`, and `bitmask_hex`.
- `NOTES.md`: this summary document.
