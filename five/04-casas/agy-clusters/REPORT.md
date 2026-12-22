# Phase 2 Degree-12 Casas–Alvero: 2-adic, 3-adic, and 11-adic Cluster Obstructions

All work is local to `/Users/piousvir/Documents/math/five/04-casas/agy-clusters`. Every symbolic identity and elimination below is unconditional over $\mathbb{C}$ (equivalently $\overline{\mathbb{Q}}$), with zero unverified assumptions on ramification or number of distinct roots.

## 1. Fundamental Framework: Integral Binomial-Basis Coefficients

Write a monic degree-12 Casas–Alvero polynomial in the binomial basis:
$$P(x) = \sum_{j=0}^{12} \binom{12}{j} a_j x^{12-j}, \qquad a_0 = 1.$$
For each $k \in \{1, \dots, 11\}$, pick a witness root $s_k$ with $P(s_k) = D^{[k]} P(s_k) = 0$, and let $s_0$ be any root of $P$. Setting $i = 12 - k$, the divided Hasse derivative condition $D^{[12-i]} P(s_{12-i}) / \binom{12}{i} = 0$ yields the triangular recurrence
$$a_i = -\sum_{j=0}^{i-1} \binom{i}{j} a_j s_{12-i}^{i-j} \qquad (i = 1, \dots, 12).$$

**Lemma 1 (Integral binomial-basis coefficients).** For any non-archimedean valuation $v$ on the splitting field of $P$ (normalized so $v(p) = 1$) such that every root $\alpha$ satisfies $v(\alpha) \ge 0$, every witness satisfies $v(s_k) \ge 0$, and hence by induction $v(a_i) \ge 0$ for all $i = 0, \dots, 12$.

---

## 2. Unconditional Structural Theorems Over $\mathbb{C}$

All theorems below were verified symbolically in exact $\mathbb{Z}$-arithmetic by [final_check_all.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/final_check_all.py).

### Theorem T0 (11-adic exclusion $s_1 \neq s_{11}$ & Hensel rigidity of `../profiles.py`)
For every non-pure degree-12 Casas–Alvero polynomial $P$ over $\mathbb{C}$, **$s_1 \neq s_{11}$** (no multiple root equals the centroid).

*Proof.* Shift $s_1 \mapsto 0$ and scale so $\min_\alpha v_{11}(\alpha) = 0$. Since $11 \mid \binom{12}{j}$ for $2 \le j \le 10$ and $\binom{12}{1} = \binom{12}{11} = 12 \equiv 1 \pmod{11}$, Lemma 1 gives
$$P(x) \equiv x^{12} + a_1 x^{11} + a_{11} x + a_{12} \pmod{\mathfrak{p}_{11}}.$$
Because $s_1 = 0$ is a multiple root, $a_{11} = a_{12} = 0$. If $s_{11} = 0$, then $a_1 = -s_{11} = 0$, so $P(x) \equiv x^{12} \pmod{\mathfrak{p}_{11}}$, contradicting $\min_\alpha v_{11}(\alpha) = 0$. $\blacksquare$

*Corollary.* Every non-pure degree-12 Casas–Alvero polynomial normalizes WLOG to **$s_1 = 0, s_{11} = 1$** ($s_0 = 0$). Under this normalization:
1. Every root is automatically $11$-integral (if $m = \min_\alpha v_{11}(\alpha) < 0$, scaling $x \mapsto \pi^{-m} x$ sends $s_{11}$ into $\mathfrak{p}_{11}$ and gives $Q(x) \equiv x^{12} \pmod{\mathfrak{p}_{11}}$, contradiction).
2. $P(x) \equiv x^{11}(x - 1) \pmod{\mathfrak{p}_{11}}$. By Hensel's lemma, **$1$ is the unique root of $P$ in $1 + \mathfrak{p}_{11}$**, and the other 11 roots satisfy $v_{11}(\alpha) > 0$.
3. Defining $S = \{i \in \{2, \dots, 10\} : s_{12-i} = 1\}$, we have $s_{12-i} = 1$ **exactly in $\mathbb{C}$** for every $i \in S$ (plus $s_{11} = 1$), and $v_{11}(s_{12-i}) > 0$ for all $i \in \{2, \dots, 10\} \setminus S$.
4. Letting $\epsilon = \min_{i \notin S} v_{11}(s_{12-i}) > 0$ (arbitrary ramification allowed), induction gives $a_i \equiv \bar{a}_i(S) \pmod{\mathfrak{p}_{11}^\epsilon}$. Since $P(1) = 0$, the rational integer $-1 + \sum_{j=2}^{10} \frac{\binom{12}{j}}{11} \bar{a}_j(S)$ vanishes modulo $\mathfrak{p}_{11}^\epsilon$, hence modulo $11$. Therefore **$S$ MUST be one of the 48 profiles in [profiles.py](/Users/piousvir/Documents/math/five/04-casas/profiles.py)**.

### Theorem T1 (2-adic $(8, 4)$ cluster law — extending $s_4 \neq s_8$)
For every non-pure degree-12 Casas–Alvero polynomial $P$ over $\mathbb{C}$, there is a unique $(8, 4)$ ultrametric cluster partition $A \sqcup B$ of the 12 roots ($|A| = 8, |B| = 4$) at $p = 2$ such that
$$s_4, s_{10} \in A \qquad \text{and} \qquad s_8, s_2 \in B.$$
In particular, **$\{s_4, s_{10}\} \cap \{s_8, s_2\} = \emptyset$** (proving $s_4 \neq s_8$, $s_4 \neq s_2$, $s_{10} \neq s_8$, $s_{10} \neq s_2$).

*Proof.* Since $2 \mid \binom{12}{j}$ for $j \notin \{0, 4, 8, 12\}$, shifting $s_4 \mapsto 0$ and scaling $\min_\alpha v_2(\alpha) = 0$ gives $a_8 = a_{12} = 0$, $v_2(a_4) = 0$, and $P(x) \equiv x^8(x - s_8)^4 \pmod{\mathfrak{p}_2}$ with $v_2(s_8) = 0$. Rescaling $s_8 = 1$, exact substitution of $a_4 = -1 - 4a_1 - 6a_2 - 4a_3$ into $P(1) = 0$ yields the identity
$$P(1) - (2 + 66 a_{10}) \equiv 0 \pmod{4}$$
(every coefficient of $P(1) - (2 + 66a_{10})$ is divisible by $4$). Thus $v_2(2 + 66a_{10}) \ge 2$, forcing $a_{10} \equiv 1 \pmod{\mathfrak{p}_2}$. Then:
- $D^{[2]}P(s_2)/66 \equiv s_2^{10} + a_2 s_2^8 + 1 \equiv 0 \pmod{\mathfrak{p}_2} \implies s_2 \equiv 1 \pmod{\mathfrak{p}_2}$ ($s_2 \in B$) and $a_2 \equiv 0 \pmod{\mathfrak{p}_2}$.
- $D^{[10]}P(s_{10})/66 \equiv s_{10}^2 + a_2 \equiv 0 \pmod{\mathfrak{p}_2} \implies s_{10} \equiv 0 \pmod{\mathfrak{p}_2}$ ($s_{10} \in A$). $\blacksquare$

### Theorem T2 (2-adic secondary law when $s_4 = s_{10}$ and $s_8 = s_2$)
If additionally $s_4 = s_{10}$ and $s_8 = s_2$, then in the $(8, 4)$ partition $A \sqcup B$:
- $(s_1, s_{11})$ lies in opposite clusters ($A \times B$ or $B \times A$), and
- if $(s_1, s_{11}) \in B \times A$, then $(s_3, s_9)$ also lies in opposite clusters.

*Proof.* Under $s_4 = s_{10} = 0$ ($a_2 = a_8 = a_{12} = 0$) and $s_8 = s_2 = 1$, solving for $a_4, a_{10}$ and substituting into $P(1) = 0$ yields the exact identity
$$P(1) - 4(1 + a_1 + a_{11}) \equiv 0 \pmod{8},$$
forcing $a_1 + a_{11} \equiv 1 \pmod{\mathfrak{p}_2}$. Evaluating the mod-2 Hasse recurrences leaves only `(s1, s11, s3, s9)` in $\{(0,1,*,*), (1,0,0,1), (1,0,1,0)\}$. $\blacksquare$

### Theorem T3 (3-adic $(9, 3)$ cluster law — extending $s_3 \neq s_9$)
For every non-pure degree-12 Casas–Alvero polynomial $P$ over $\mathbb{C}$, there is a unique $(9, 3)$ ultrametric cluster partition $C \sqcup D$ of the 12 roots ($|C| = 9, |D| = 3$) at $p = 3$ such that $s_3 \in C$, $s_9 \in D$, and under $C \mapsto 0, D \mapsto 1$, the 5-tuple $(s_1, s_2, s_6, s_{10}, s_{11})$ belongs to the **6-element set** (out of 32):
$$\{(0,1,1,0,0),\ (0,1,1,1,0),\ (1,0,0,0,1),\ (1,0,1,0,0),\ (1,1,0,0,1),\ (1,1,0,1,0)\}.$$

*Proof.* Since $3 \mid \binom{12}{j}$ for $j \notin \{0, 3, 9, 12\}$, shifting $s_3 \mapsto 0$ and scaling $\min_\alpha v_3(\alpha) = 0$ gives $a_9 = a_{12} = 0$, $v_3(a_3) = 0$, and $P(x) \equiv x^9(x - s_9)^3 \pmod{\mathfrak{p}_3}$ with $v_3(s_9) = 0$. Rescaling $s_9 = 1$ and substituting $a_3 = -1 - 3a_1 - 3a_2$ into $P(1) = 0$ yields the exact identity
$$P(1) - 3(-1 - a_6 + a_{10} + a_{11}) \equiv 0 \pmod{9},$$
forcing $a_6 \equiv a_{10} + a_{11} - 1 \pmod{\mathfrak{p}_3}$. Evaluating the mod-3 divided Hasse recurrences over $\{0, 1\}^{11}$ with $s_3 = 0, s_9 = 1$ yields the 6 allowed 5-tuples above. $\blacksquare$

*Corollaries.* Over $\mathbb{C}$:
- $(s_1, s_{11}) \notin C \times D$.
- $s_1 \in C \implies s_2, s_6 \in D$, and $s_{11} \in D \implies s_1 \in D,\ s_6, s_{10} \in C$.
- None of $s_1 = s_2 = s_3$, $s_1 = s_6 = s_3$, $s_{11} = s_6 = s_9$, $s_{11} = s_{10} = s_9$, or $s_1 = s_{11} = s_6$ can hold.

### Theorem T6 (3-adic $D$-cluster rigidity)
If $s_1 = 0$ and $s_{11} = 1$ both lie in the 3-cluster $D$ ($|D| = 3$), then $D = \{0, 0, 1\}$ (multiplicity of $0$ is exactly $2$, multiplicity of $1$ is exactly $1$), **$s_2 \neq 0$**, and the scaling exponent $m_3 = -\min_\alpha v_3(\alpha) > 0$ satisfies $m_3 = 1 + v_3(b_{10}) \ge 1$ (and $m_3 > 1$ for $S \in \{(3,8), (3,4,5)\}$).

*Proof.* Scale $y = \lambda x$ with $v_3(\lambda) = m_3 > 0$, so $b_j = \lambda^j a_j \in \mathcal{O}_3$ and $P_s(y) \equiv y^3(y - \gamma)^9 \pmod{\mathfrak{p}_3}$, giving $v_3(b_9) = 0$ and $b_{11} = b_{12} = 0$. In $P_s(\lambda) = \sum_{j=0}^{10} \binom{12}{j} b_j \lambda^{12-j} = 0$, the $j=9$ term $220 b_9 \lambda^3$ has valuation exactly $3m_3$, while every term $0 \le j \le 8$ has valuation $v_3(\binom{12}{j}) + v_3(b_j) + (12-j)m_3 \ge (12-j)m_3 > 3m_3$. By the ultrametric triangle inequality, $b_{10} \neq 0$ (so $s_2 \neq 0$) and $v_3(66 b_{10} \lambda^2) = 1 + v_3(b_{10}) + 2m_3 = 3m_3$, giving $m_3 = 1 + v_3(b_{10})$. For $S \in \{(3,8), (3,4,5)\}$, T3 forces $b_{10} \equiv 0 \pmod{\mathfrak{p}_3}$, so $m_3 > 1$. $\blacksquare$

---

## 3. Elimination of the 48 Centroid Profiles in `../profiles.py`

Since every element of $\text{ones}(S) = \{11\} \cup \{12 - i : i \in S\}$ satisfies $s_k = 1$ **exactly** in $\mathbb{C}$ (Theorem T0), we test compatibility with T1 and T3 directly on $\text{ones}(S)$:

| Criterion | Eliminated | Surviving |
|---|---:|---:|
| T1 (2-adic $\{s_4, s_{10}\} \cap \{s_8, s_2\} = \emptyset$) | 29 / 48 | 19 / 48 |
| T3 (3-adic $(9, 3)$ 6-tuple law) | 27 / 48 | 21 / 48 |
| **T1 $\cup$ T3 (unconditional over $\mathbb{C}$)** | **39 / 48** | **9 / 48** |

The **exact 9 surviving centroid profiles** are:

| $S$ | $\{11\} \cup (12 - S)$ (witnesses $= 1$) | Forced 3-adic placement of $(0, 1)$ | $m=4$ partitions surviving T0–T3, T6 |
|---|---|---|---:|
| `(3, 8)` | `[4, 9, 11]` | both in $D$ ($D=\{0,0,1\}$, $m_3 > 1$, $s_2 \in C$) | 72 / 966 |
| `(5, 6)` | `[6, 7, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 36 / 966 |
| `(6, 8)` | `[4, 6, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 72 / 966 |
| `(6, 9)` | `[3, 6, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 222 / 966 |
| `(7, 9)` | `[3, 5, 11]` | $(0 \in D, 1 \in C)$ or both in $C$ | 103 / 966 |
| `(3, 4, 5)` | `[7, 8, 9, 11]` | both in $D$ ($D=\{0,0,1\}$, $m_3 > 1$, $s_2 \in C$) | 24 / 301 |
| `(5, 6, 7)` | `[5, 6, 7, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 12 / 301 |
| `(5, 6, 9)` | `[3, 6, 7, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 72 / 301 |
| `(5, 6, 7, 9)` | `[3, 5, 6, 7, 11]` | $0 \in D, 1 \in C$ ($m_3 = 0$) | 23 / 90 |

All 24 profiles with $|S| \ge 5$ are unconditionally eliminated. None of the 9 survivors has $2 \in \text{ones}(S)$ or $10 \in \text{ones}(S)$ (i.e. $s_2 \neq 1$ and $s_{10} \neq 1$).

*(Caveat: checking $\mathbb{Z}_p$-solvability of the exact linear system alone gives 0/9 additional kills among these 9 survivors.)*

---

## 4. Complete Elimination of All Witness Partitions With $m \le 3$ Distinct Witnesses

Let $m = |\{s_1, \dots, s_{11}\}|$ be the number of distinct witnesses (strictly stronger than counting distinct roots of $P$).

- **$m = 1$**: pure power $(x - r)^{12}$.
- **$m = 2$** ($S(11, 2) = 1{,}023$ partitions):
  - $511$ have $s_1 = s_{11}$ — eliminated by **T0**.
  - $512$ have $s_1 \neq s_{11}$ — **T1** alone leaves $64$, **T1+T2** leaves $48$, **T3** alone leaves $32$, and **T1+T3 leaves $0 / 512$**.
- **$m = 3$** ($S(11, 3) = 28{,}501$ partitions):
  - $9{,}330$ have $s_1 = s_{11}$ — eliminated by **T0**.
  - $19{,}171$ have $s_1 \neq s_{11}$:
    - **T1+T2+T3** leaves $396 / 19{,}171$.
    - Adding **mod-11 Hensel profile membership** (Theorem T0) leaves **$29 / 19{,}171$** across 6 profiles: `(3,8): 4`, `(3,4,5): 2`, `(6,9): 12`, `(7,9): 2`, `(5,6,9): 6`, `(5,6,7,9): 3`.
    - **T6** independently kills all $6$ partitions in `(3,8)` and `(3,4,5)` (forcing $s_2 = s_{10} = w$, contradicting T1), leaving $23$.
    - For **all 29 / 29** surviving $m = 3$ partitions (with witnesses $\{0, 1, w\}$), the exact triangular recurrence uniquely gives $a_i(w) \in \mathbb{Z}[w]$, and the exact resultant over $\mathbb{Z}$ satisfies
      $$\operatorname{Res}_w\!\bigl(P(1; w),\; P(w; w)/w^2\bigr) \neq 0.$$
      Hence **0 / 28,501** three-witness partitions have any solution over $\mathbb{C}$ (certificates recorded in [results.json](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/results.json)).
- **$m = 4$**: Only **636** partitions across the 9 surviving profiles survive T0–T3 and T6 (table above).

**Main Corollary.** Every non-pure degree-12 Casas–Alvero polynomial over $\mathbb{C}$ has **at least $m \ge 4$ distinct witnesses** and realizes one of the **9** centroid profiles listed above.

---

## 5. Artifacts

- [final_check_all.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/final_check_all.py) — self-contained verification of T0, T1, T2, T3, T6, the 48-profile audit, all 29 exact $m=3$ resultant certificates, and the $m=4$ survival counts (runtime `0.87s`).
- [results.json](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/results.json) — machine-readable summary and $m=3$ resultant certificates.
- [aligned_9_check.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/aligned_9_check.py) — coordinate-aligned 2-adic/3-adic cluster placement table for the 9 surviving profiles.
- [partition_elimination.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/partition_elimination.py), [check_23_m3.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/check_23_m3.py), [check_D_deep.py](/Users/piousvir/Documents/math/five/04-casas/agy-clusters/check_D_deep.py) — supporting symbolic and elimination scripts.
