# Independent Adversarial Audit: Scenario Coverage & Projective Algebra (`n=12` Casas–Alvero)

**Verdict: NO ERRORS / NO SOUNDNESS GAPS found** in [profiles.py](file:///Users/piousvir/Documents/math/five/04-casas/profiles.py), [scenarios.py](file:///Users/piousvir/Documents/math/five/04-casas/scenarios.py), [clusters.py](file:///Users/piousvir/Documents/math/five/04-casas/clusters.py), [weighted.py](file:///Users/piousvir/Documents/math/five/04-casas/weighted.py), [projective.py](file:///Users/piousvir/Documents/math/five/04-casas/projective.py), or the 157 entries in [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json). A few proof-exposition and reproducibility items are noted below.

Scope excluded per instructions: 11-adic scaling / Newton slopes and Jacobian checks.

---

## 1. Scenario Coverage Audit ([audit_scenarios.py](file:///Users/piousvir/Documents/math/five/04-casas/agy-review/audit_scenarios.py))

1. **Normalization & mod-11 profiles ([profiles.py](file:///Users/piousvir/Documents/math/five/04-casas/profiles.py))** — **Verified exact (48 profiles)**.
   - By Hilbert's Nullstellensatz, a non-pure monic degree-12 Casas–Alvero polynomial over $\mathbb{C}$ (with chosen witnesses $y_1,\dots,y_{11}$ for orders $11,\dots,1$, translated so $y_{11}=0$ and some $y_i\neq 0$) gives one over a number field $K$.
   - Picking a place $v\mid 11$ of $K$ and scaling so $\min_{1\le i\le 10} v(y_i)=0$ yields $a_i\in\mathcal{O}_v$, $a_{11}=a_{12}=0$. Since $11\mid\binom{12}{i}$ for $2\le i\le 10$, $P(x)\equiv x^{11}(x-y_1)\pmod{\mathfrak{m}_v}$. Since some $y_i\not\equiv 0$, this forces $v(y_1)=0$ (so $y_1\neq y_{11}$). Scaling by $y_1^{-1}$ sets $y_1=1$ while keeping all $y_i\in\mathcal{O}_v$ and reducing $P(x)\equiv x^{11}(x-1)\pmod{\mathfrak{m}_v}$.
   - **Hensel uniqueness**: $1$ is a simple root of $x^{11}(x-1)\pmod{11}$ ($P'(1)\equiv 1\pmod{11}$). Every root of $P$ in $\mathcal{O}_v$ congruent to $1\pmod{\mathfrak{m}_v}$ must equal $1$ *exactly*. Thus $S=\{i\in\{2,\dots,10\}:y_i\equiv 1\pmod{\mathfrak{m}_v}\}=\{i\in\{2,\dots,10\}:y_i=1\}$.
   - **Mod-121 invariance**: Because $a_0=1, a_1=-1, a_{11}=a_{12}=0$ are exact and $11\mid\binom{12}{i}$ for $2\le i\le 10$, $\sum_{i=0}^{10}\binom{12}{i}\bar{a}_i\in 11\mathbb{Z}\cap 11\mathfrak{m}_v = 121\mathbb{Z}$ for any integer lifts $\bar{a}_i$ (even if $v/11$ is ramified). Independently confirmed lift-invariance over all $2^9=512$ subsets $S\subseteq\{2,\dots,10\}$ using ordinary derivatives.
   - Count matches exactly: **48 profiles**, $|S|\in\{2,\dots,7\}$ (`{5: 13, 4: 13, 6: 6, 3: 6, 7: 5, 2: 5}`). Both $S=\emptyset$ ($P(1)\equiv 110\pmod{121}$) and $S=\{2,\dots,10\}$ ($P(1)\equiv 11\pmod{121}$) are excluded.

2. **Witness scenarios ([scenarios.py](file:///Users/piousvir/Documents/math/five/04-casas/scenarios.py))** — **Verified exact (24 active profiles, 21,755 scenarios)**.
   - `well(w)` ($y_3\neq y_9$, $y_4\neq y_8$): Valid via Lucas' theorem ($2\mid\binom{12}{i}$ for $i\notin\{0,4,8,12\}$; $3\mid\binom{12}{i}$ for $i\notin\{0,3,9,12\}$). If $y_j=y_{12-j}$ ($j\in\{8,9\}$), translating that common root to $0$ and scaling at a place $v\mid p$ so $\min_{1\le i\le 11}v(\tilde{y}_i)=0$ (possible since $y_1\neq y_{11}$) gives $\tilde{P}(x)\equiv x^{12}\pmod{\mathfrak{m}_v}$, contradiction.
   - All 24 inactive profiles are killed precisely because $\{3,9\}\subseteq S$ or $\{4,8\}\subseteq S$.
   - Independent enumeration with **no** `hi=7` cap reproduces the exact same **21,755** scenarios (`7,637` dropped by `well(w)`), with maximum free-label count $r=7$ (since $|S|\ge 2\implies 9-|S|\le 7$).

3. **Mod-2 and mod-3 divided tests & root capacities ([clusters.py](file:///Users/piousvir/Documents/math/five/04-casas/clusters.py))** — **Verified exact (2,717 candidates)**.
   - For $p=2$ ($j=8, k=4$) and $p=3$ ($j=9, k=3$): `well(w)` ensures $y_j\neq y_k$, allowing normalization $\tilde{y}_j=0, \tilde{y}_k=1$. At any place $v\mid p$ of $K$, $\min_{1\le i\le 11} v(\tilde{y}_i)=0$ automatically (if negative, scaling by $\alpha$ with $v(\alpha)=-\min v(\tilde{y}_i)>0$ makes $v(\alpha\tilde{y}_k)>0$ and reduces the scaled polynomial to $x^{12}\pmod{\mathfrak{m}_v}$, contradiction).
   - Thus $\tilde{y}_i,\tilde{a}_i\in\mathcal{O}_v$ and $\tilde{P}(x)\equiv x^j(x-1)^k\pmod{\mathfrak{m}_v}$ (verified identically for $p=2,3$).
   - Substituting exact relations $\tilde{a}_0=1, \tilde{a}_j=\tilde{a}_{12}=0, \tilde{a}_k=-\sum_{i=0}^{k-1}\binom{k}{i}\tilde{a}_i$ into $\tilde{P}(1)=0$ leaves every coefficient $c_i$ divisible by $p$, so $P(1)\in p\mathbb{Z}\cap p\mathfrak{m}_v = p^2\mathbb{Z}$ for any integer lifts. Independently verified lift-invariance mod $p^2$ on all $512$ tuples for each $p\in\{2,3\}$: **128** tuples for $p=2$, **96** tuples for $p=3$ (exact match).
   - Equality partition consistency (`(e&b) in (0,e)`), multiplicity lower bound $d=12-\max\{i\in\{1,\dots,10\}:w[i]\neq 0\}$ on label $0$ (since $a_i=0$ for $i>12-d$ implies $x^d\mid P(x)$), and side capacities (`side1 <= 12-j`, `side0 <= j`) all match independently.
   - Exact candidate count: **2,717** (`[0, 16, 308, 1027, 977, 341, 46, 2]` for $r=0,\dots,7$).
   - All **157** cases in [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json) lie in these 2,717 candidates (`r=1: 6, r=2: 43, r=3: 72, r=4: 36`).

---

## 2. Projective Algebra & Independent Reruns

### Equation & homogenization verification ([audit_projective.py](file:///Users/piousvir/Documents/math/five/04-casas/agy-review/audit_projective.py))
- Independently constructed monic $P(x)$ from ordinary derivatives $P^{(12-i)}(y_i)/(12-i)!=0$, divided by $x^d$, and took successive synthetic remainders at $1, x_2, \dots, x_{r+1}$:
  - **157/157** cases match [weighted.py](file:///Users/piousvir/Documents/math/five/04-casas/weighted.py) coefficient-for-coefficient over $\mathbb{Z}$.
  - **16/16** representative cases across $r=1..4$ additionally match SymPy `sp.diff` + `sp.div` and the divided-difference identity $r_k = F[1,x_2,\dots,x_k]$ identically.
  - Across **all 2,717** candidates, **0** have an identically-zero equation in `rems(w, True)`.
  - Across all **157** cases in [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json): `d = 2` for all 157; `F(0) != 0` over $\mathbb{Z}$ for all 157; **0** zero equations and **0** top-degree drops mod $32003$; **0** malformed Singular syntax tokens in `field_code`.
- **Soundness of projective reduction**: Homogenizing each $f_k\in\mathbb{Z}[x_2,\dots,x_{r+1}]$ to its actual $\mathbb{Z}$-degree $d_k=\deg_{\mathbb{Z}}(f_k)$ and reducing mod $q$ gives $F_k\in\mathbb{F}_q[x_2,\dots,x_{r+1},z]$. Any solution in $\overline{\mathbb{Q}}^{r}$ yields a nonzero point in $\mathbb{P}^r(\overline{\mathbb{F}}_q)$ via $v$-adic scaling at $v\mid q$. Proving `std(aff) = (1)` excludes $\bar{z}\neq 0$; proving `vdim(std(at_inf)) >= 0` (finite-dimensional homogeneous quotient) implies $V(I_\infty)\subseteq\{0\}$, excluding $\bar{z}=0$.

### Independent Singular 4.4.1 reruns ([rerun_singular.py](file:///Users/piousvir/Documents/math/five/04-casas/agy-review/rerun_singular.py))
No code imported from `weighted.py` or `projective.py`. Max 2 CPUs.

| Run | Cases | Prime `q` | Order | Var / Elim order | Mode / Algo | Result | Wall time | Output |
|---|---:|---:|---|---|---|---|---:|---|
| `q31991_Dp_rev` | **157/157** | `31991` | `Dp` (deglex) | reversed / reversed (`x_{r+1}..x_2,1`) | `two` / `std` | **157 PASS, 0 FAIL, 0 dd, 0 stderr** | 354.0s | [rerun_q31991_Dp_rev.json](file:///Users/piousvir/Documents/math/five/04-casas/agy-review/rerun_q31991_Dp_rev.json) |
| `q10007_hom_slimgb` | **125/125** (`r<=3` all 121 + 4 `r=4`: `002110345`, `002111345`, `211134055`, `211134553`) | `10007` | `dp` | normal / normal | `hom` (with `z`) / `slimgb` | **125 PASS, 0 FAIL, 0 dd, 0 stderr** | 32.8s | [rerun_q10007_hom_slimgb.json](file:///Users/piousvir/Documents/math/five/04-casas/agy-review/rerun_q10007_hom_slimgb.json) |

- **Cross-check vs [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json)**: **0** `INF vdim` mismatches across all 157 cases (including the non-generic values `62`, `394`, `2227`, `2229`, `2232`, `2247`), and every `AFF` returned `0 1`.
- In `q10007_hom_slimgb`, every `HOM vdim` equals the exact Bézout product $\prod_{k=0}^r (10-k)$: `90` (`r=1`), `720` (`r=2`), `5040` (`r=3`), `30240` (`r=4`).

---

## 3. Minor Notes / Hardening Recommendations (No Soundness Bugs)

1. **Unstated lemmas in the source scripts**: The written proof must explicitly justify (a) Nullstellensatz reduction $\mathbb{C}\to\overline{\mathbb{Q}}$, (b) why $y_1\neq y_{11}$ and $v(y_i)\ge 0$ at $v\mid 11$, (c) Hensel uniqueness forcing $y_i=1$ for $i\in S$, (d) why `well(w)` holds via $p=2,3$ Lucas vanishing, and (e) why `hi=7` is exhaustive ($|S|\ge 2$).
2. **Description discrepancy (`F=P/x^2` vs `F=P/x^d`)**: [weighted.py](file:///Users/piousvir/Documents/math/five/04-casas/weighted.py) divides by $x^d$ with $d=12-\max\{i\in\{1,\dots,10\}:w[i]\neq 0\}\ge 2$, which is strictly stronger and exact (for all 157 cases in `projective-first.json`, $d=2$).
3. **Misleading variable name in [clusters.py:31](file:///Users/piousvir/Documents/math/five/04-casas/clusters.py#L31)**: `zero_side` actually counts the multiplicity lower bound of the **`1`-side** (bit `1` in `b`, capacity $12-j$), and `len(m)+d-1-zero_side` counts the **`0`-side** (capacity $j$). The inequalities themselves are correct.
4. **Provenance metadata in [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json)**: The JSON stores only the two Singular output lines per case—not the prime `q`, algorithm (`std` vs `slimgb`), Singular version, or `stderr`. Also [run_q.py](file:///Users/piousvir/Documents/math/five/04-casas/run_q.py) checks only `stdout` and ignores `stderr`. Recording those fields (and asserting empty `stderr`) improves artifact reproducibility.
5. **Minor**: In [projective-first.json](file:///Users/piousvir/Documents/math/five/04-casas/proof/projective-first.json), 12 cases (`002110012`, `002110013`, `002111012`, `002111013`, `002111023`, `002111032`, `002111332`, `002112012`, `022110012`, `022111012`, `022111332`, `022112012`) are outside `run_q.py`'s `planned()` set from `slopes.log` (consistent with being selected by other methods, and all 12 are valid candidates that passed both independent reruns).
