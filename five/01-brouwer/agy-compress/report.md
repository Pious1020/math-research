# Brouwer Phase 2: Split Graph Compression and the Centered Split Laplacian

**Directory:** `/Users/piousvir/Documents/math/five/01-brouwer/agy-compress`  
**Verification script:** [verify.py](/Users/piousvir/Documents/math/five/01-brouwer/agy-compress/verify.py) (all checks passed, zero failures).

## 0. Setup and Notation

Let $G = (C, I; B)$ be a simple split graph on $n = c + s$ vertices, partitioned into a clique $C$ of size $c \ge 1$ and an independent set $I$ of size $s \ge 1$, with bipartite incidence matrix $B \in \{0,1\}^{c \times s}$. Let
- $r_i = \sum_{j=1}^s B_{ij}$ ($1 \le i \le c$), $D_C = \operatorname{diag}(r_1,\dots,r_c)$, so $d_i = c - 1 + r_i$ for $i \in C$;
- $q_j = \sum_{i=1}^c B_{ij}$ ($1 \le j \le s$), $D_I = \operatorname{diag}(q_1,\dots,q_s)$, $\overline{D}_I = c I_s - D_I$, so $d_j = q_j$ for $j \in I$;
- $e(B) = \sum_{i,j} B_{ij}$, $m = |E(G)| = \binom{c}{2} + e(B)$.

The Laplacian of $G$ in block form on $C \sqcup I$ is
$$L(G) = \begin{pmatrix} c I_c - J_c + D_C & -B \\ -B^T & D_I \end{pmatrix},$$
with eigenvalues $\lambda_1(G) \ge \lambda_2(G) \ge \dots \ge \lambda_{n-1}(G) \ge \lambda_n(G) = 0$, partial sums $s_k(G) = \sum_{i=1}^k \lambda_i(G)$, and Brouwer deficit
$$\Delta_k(G) := m + \binom{k+1}{2} - s_k(G) \qquad (1 \le k \le n).$$
A split graph $G = (C,I;B)$ is **threshold** iff $G$ is $P_4$-free, equivalently iff $B$ contains no $2 \times 2$ permutation submatrix $\begin{pmatrix}1&0\\0&1\end{pmatrix}$ or $\begin{pmatrix}0&1\\1&0\end{pmatrix}$ (i.e., after permuting rows and columns, $B$ is a Ferrers matrix).

Define the **centered split Laplacian**
$$M := L(G) - c I_n = \begin{pmatrix} D_C - J_c & -B \\ -B^T & -\overline{D}_I \end{pmatrix},$$
and its **normalized nuclear-norm deficit**
$$\delta(G) := \frac{c(s+1) - \|M\|_1}{2} = \frac{cs - \sum_{i=1}^{n-1} |\lambda_i(G) - c|}{2},$$
where $\|M\|_1 = \sum_{i=1}^n |\lambda_i(G) - c|$ is the Schatten 1-norm (the second equality uses $|\lambda_n(G) - c| = c$).

Finally, define the near-case deficit function
$$f(t) := t - 2 - \frac{\sqrt{t^2 - 4t + 8} + \sqrt{t^2 - 4t}}{2} \qquad (t \ge 4).$$

---

## 1. Theorem 1 (Self-Dual Reduction to Centered Nuclear Norm) — PROVED

For any split graph $G = (C, I; B)$ with $|C| = c \ge 1$, $|I| = s \ge 1$, $n = c + s$:

1. **Self-duality:** $\delta(G) = \delta(\overline{G})$, where $\overline{G} = (I, C; J_{s\times c} - B^T)$.
2. **Spectral localization:** $\lambda_{c+1}(G) \le c$, and if $c \ge 2$ then $\lambda_{c-1}(G) \ge c$.
3. **Global deficit bound:** For every $k \in \{1, \dots, n\}$,
   $$\Delta_k(G) \ge \delta(G) + \begin{cases} \binom{c-k}{2} & \text{if } k \le c-1, \\ \binom{k-c+1}{2} & \text{if } k \ge c. \end{cases}$$
   Moreover, $\Delta_c(G) = \delta(G)$ whenever $\lambda_c(G) \ge c$, and $\Delta_{c-1}(G) = \delta(G)$ whenever $c \ge 2$ and $\lambda_c(G) \le c$.
4. **Exact threshold equality:** If $G$ is threshold, then $\delta(G) = 0$.

### Proof

**(1)** For $1 \le i \le n-1$, $\lambda_i(G) = n - \lambda_{n-i}(\overline{G})$, hence $\lambda_i(G) - c = s - \lambda_{n-i}(\overline{G})$. Summing absolute values gives
$$\sum_{i=1}^{n-1} |\lambda_i(G) - c| = \sum_{j=1}^{n-1} |\lambda_j(\overline{G}) - s|,$$
and $cs$ is symmetric in $c$ and $s$, so $\delta(G) = \delta(\overline{G})$.

**(2)** Since $G$ is a spanning subgraph of the complete split graph $K_c \vee \overline{K}_s$, we have $L(K_c \vee \overline{K}_s) - L(G) = L(\overline{B}) \succeq 0$, where $\overline{B} = J_{c\times s} - B$. The spectrum of $L(K_c \vee \overline{K}_s)$ is $(n^c, c^{s-1}, 0)$ (eigenvectors: $\{ (x,0): x \perp \mathbf{1}_c\}$ and $(s\mathbf{1}_c, -c\mathbf{1}_s)$ at $n$; $\{(0,y): y \perp \mathbf{1}_s\}$ at $c$; $\mathbf{1}_n$ at $0$). By Weyl monotonicity, $\lambda_{c+1}(G) \le \lambda_{c+1}(K_c \vee \overline{K}_s) = c$. Applying the same inequality to $\overline{G} = (I, C; \overline{B}^T)$ yields $\lambda_{s+1}(\overline{G}) \le s$. For $c \ge 2$, $\lambda_{c-1}(G) = n - \lambda_{s+1}(\overline{G}) \ge n - s = c$.

**(3)** Let $\mu_i := \lambda_i(G) - c$. Note that $\sum_{i=1}^n \mu_i = 2m - cn = c(c-1) + 2e(B) - c(c+s) = 2e(B) - c(s+1)$.
Also $m + \binom{c+1}{2} = \binom{c}{2} + \binom{c+1}{2} + e(B) = c^2 + e(B)$, and $m + \binom{c}{2} = c(c-1) + e(B)$.

By (2), $\mu_i \ge 0$ for $i \le c-1$ and $\mu_i \le 0$ for $i \ge c+1$. Thus only the sign of $\mu_c$ varies:
- **Case $\mu_c \ge 0$:**
  $$\|M\|_1 = \sum_{i=1}^c \mu_i - \sum_{i=c+1}^n \mu_i = 2\sum_{i=1}^c \mu_i - \sum_{i=1}^n \mu_i = 2(s_c(G) - c^2) - 2e(B) + c(s+1).$$
  Hence $\delta(G) = c^2 + e(B) - s_c(G) = \Delta_c(G)$. For $c \ge 2$, $\Delta_{c-1}(G) = \Delta_c(G) + (\lambda_c - c) \ge \delta(G)$.
- **Case $\mu_c < 0$:** (Note $c \ge 2$ or $k=c=1$ directly.)
  $$\|M\|_1 = \sum_{i=1}^{c-1} \mu_i - \sum_{i=c}^n \mu_i = 2\sum_{i=1}^{c-1} \mu_i - \sum_{i=1}^n \mu_i = 2(s_{c-1}(G) - c(c-1)) - 2e(B) + c(s+1).$$
  Hence $\delta(G) = c(c-1) + e(B) - s_{c-1}(G) = \Delta_{c-1}(G)$, and $\Delta_c(G) = \Delta_{c-1}(G) + (c - \lambda_c) > \delta(G)$.
  (When $c = 1$ and $\mu_1 < 0$, $\sum_{i=1}^0 = 0$, giving $\delta(G) = e(B) = m = \Delta_0(G)$ and $\Delta_1(G) = m + 1 - \lambda_1(G) > m = \delta(G)$.)

In all cases, $\Delta_c(G) \ge \delta(G)$ and (for $c \ge 2$) $\Delta_{c-1}(G) \ge \delta(G)$.

Now for $k \ge c$: using $\lambda_i(G) \le c$ for $i = c+1, \dots, k$ (let $p = k - c \ge 0$),
$$\Delta_k(G) = \Delta_c(G) + \binom{c+p+1}{2} - \binom{c+1}{2} - \sum_{i=c+1}^k \lambda_i(G) = \Delta_c(G) + \sum_{i=c+1}^k (c - \lambda_i(G)) + \binom{p+1}{2} \ge \delta(G) + \binom{k-c+1}{2}.$$
For $k \le c-1$ (so $c \ge 2$): using $\lambda_i(G) \ge c$ for $i = k+1, \dots, c-1$ (let $p = c - k \ge 1$),
$$\Delta_k(G) = \Delta_{c-1}(G) + \binom{c-p+1}{2} - \binom{c}{2} + \sum_{i=k+1}^{c-1} \lambda_i(G) = \Delta_{c-1}(G) + \sum_{i=k+1}^{c-1} (\lambda_i(G) - c) + \binom{p}{2} \ge \delta(G) + \binom{c-k}{2}.$$
(The binomial identities are $\binom{c+p+1}{2} - \binom{c+1}{2} - pc = \binom{p+1}{2}$ and $\binom{c-p+1}{2} - \binom{c}{2} + (p-1)c = \binom{p}{2}$.)

**(4)** For any threshold graph, $\lambda(G)$ equals the conjugate degree sequence $d'(G)$ (Merris 1994), so $s_k(G) = \sum_{j=1}^k d'_j = \sum_{v \in V} \min(d_v, k)$. In a split graph, $d_u = c-1+r_u \ge c-1$ for $u \in C$ and $d_v = q_v \le c$ for $v \in I$. Letting $z = |\{u \in C : r_u = 0\}|$ and $w = |\{v \in I : q_v = c\}|$:
- $s_c(G) = \sum_{v \in V} \min(d_v, c) = c^2 - z + e(B) = m + \binom{c+1}{2} - z$, so $\Delta_c(G) = z$;
- $s_{c-1}(G) = \sum_{v \in V} \min(d_v, c-1) = c(c-1) + e(B) - w = m + \binom{c}{2} - w$, so $\Delta_{c-1}(G) = w$.
Note that $z$ and $w$ cannot both be positive (if $r_u = 0$, every $v \in I$ misses $u$, so $q_v \le c-1$). If $z = 0$, then $\lambda_c = d'_c = |\{v: d_v \ge c\}| = c + w \ge c$, so $\delta(G) = \Delta_c(G) = z = 0$. If $z \ge 1$, then $w = 0$ and $\lambda_c = d'_c = c - z < c$, so $\delta(G) = \Delta_{c-1}(G) = w = 0$. $\square$

### Consequence (Boundary Reduction)
- Assuming only $\delta(G) \ge 0$, Theorem 1(3) immediately gives $\Delta_k(G) \ge 1$ for every $k \le c-2$ and every $k \ge c+1$. Thus any near-tight case ($\Delta_k(G) < 1$) must have $k \in \{c-1, c\}$.
- Note additionally that *if* one assumes the Grone–Merris theorem ($s_k(G) \le \sum_{j=1}^k d'_j$, Bai 2011), then $\Delta_c(G) \ge z$ and $\Delta_{c-1}(G) \ge w$, so $\Delta_c(G) < 1$ forces $z = 0$ (no zero rows in $B$) and $\Delta_{c-1}(G) < 1$ forces $w = 0$ (no all-ones columns in $B$).

---

## 2. Theorem 2 (Exact Frobenius Gap under Ferrers Compression & Negative Results on Kelmans) — PROVED

1. **Exact centered Frobenius identity:** For any split graph $G = (C, I; B)$,
   $$\sum_{i=1}^{n-1} (\lambda_i(G) - c)^2 = \sum_{i=1}^c r_i^2 + \sum_{j=1}^s (c - q_j)^2.$$
2. **Convexity in $B$:** Since $M(B) = L(B) - c I_n$ is affine in $B$, $\|M(B)\|_1$ is a convex function on $[0,1]^{c\times s}$; hence its maximum over $[0,1]^{c\times s}$ is attained at vertices $B \in \{0,1\}^{c\times s}$.
3. **Strict integer Frobenius gap under compression:** Let $B^* \in \{0,1\}^{c\times s}$ be the row-Ferrers compression of $B$ (sort rows by $r_i$ non-increasing and shift all $1$s to the left, preserving every $r_i$), and let $G^* = (C, I; B^*)$. Then $q^*$ majorizes $q$, strictly iff $G$ is nonthreshold. Whenever $G$ is nonthreshold,
   $$\sum_{i=1}^{n-1} (\lambda_i(G^*) - c)^2 - \sum_{i=1}^{n-1} (\lambda_i(G) - c)^2 = \sum_{j=1}^s (q^*_j)^2 - \sum_{j=1}^s q_j^2 \ge 2.$$
   Symmetrically, column-Ferrers compression $B^{**}$ satisfies $\sum_{i=1}^c (r^{**}_i)^2 - \sum_{i=1}^c r_i^2 \ge 2$ whenever $G$ is nonthreshold.

### Proof

**(1)** Compute $\operatorname{tr}(M^2) = \sum_{i=1}^n (\lambda_i(G) - c)^2 = c^2 + \sum_{i=1}^{n-1}(\lambda_i(G) - c)^2$ directly from the blocks of $M = \begin{pmatrix} D_C - J_c & -B \\ -B^T & -\overline{D}_I \end{pmatrix}$:
- Top-left block: diagonal entries $r_i - 1$ and $c(c-1)$ off-diagonal entries $-1$, contributing $\sum_{i=1}^c (r_i - 1)^2 + c(c-1) = \sum_{i=1}^c r_i^2 - 2e(B) + c^2$.
- Off-diagonal blocks $-B, -B^T$: since $B \in \{0,1\}^{c\times s}$, they contribute $2e(B)$.
- Bottom-right block: contributes $\sum_{j=1}^s (c - q_j)^2$.

The $-2e(B)$ and $+2e(B)$ cancel, and subtracting $c^2$ gives the claimed identity.

**(2)** Immediate from convexity of the Schatten 1-norm.

**(3)** For every $t \in \{1, \dots, s\}$, the sum of the first $t$ columns of $B^*$ is $\sum_{i=1}^c \min(r_i, t)$, which is at least the sum of *any* $t$ columns of $B$ (since row $i$ contributes at most $\min(r_i, t)$ to any $t$ columns), with equality at $t = s$. Thus $q^* \succ q$. Equality holds for all $t$ iff for every $t$, the $t$ largest-sum columns of $B$ contain $\min(r_i, t)$ ones in every row $i$, which is equivalent to $B$ being Ferrers up to row/column permutation (i.e., $G$ threshold). Since $q^*, q \in \mathbb{Z}^s$, $q^* \succneqq q$ implies $q^*$ is obtained from $q$ by a nonempty sequence of Robin Hood transfers $(a,b) \mapsto (a+1, b-1)$ with $a \ge b$; each transfer increases the sum of squares by $(a+1)^2 + (b-1)^2 - a^2 - b^2 = 2(a - b + 1) \ge 2$. Since $\sum_j (c - q_j)^2 = s c^2 - 2c e(B) + \sum_j q_j^2$ and $e(B^*) = e(B)$, the difference equals $\sum_j (q^*_j)^2 - \sum_j q_j^2 \ge 2$. $\square$

### Negative Results on Naive Compression (Verified in [verify.py](/Users/piousvir/Documents/math/five/01-brouwer/agy-compress/verify.py))

1. **Column Kelmans transformation is NOT monotone for $s_c(G)$, even with no zero rows.**
   For incomparable columns $a, b$ of $B$, let $Y = S_b \setminus S_a$ ($y = |Y| \ge 1$) and let $G'$ replace column $a$ by $S_a \cup S_b$ and column $b$ by $S_a \cap S_b$. Then $L(G') - L(G)$ satisfies the exact rank-2 identity
   $$L(G') - L(G) = \alpha \alpha^T - \beta \beta^T, \qquad \alpha = \sqrt{y}\, e_a - \frac{1}{\sqrt{y}}\mathbf{1}_Y, \quad \beta = \sqrt{y}\, e_b - \frac{1}{\sqrt{y}}\mathbf{1}_Y,$$
   with $\|\alpha\|_2^2 = \|\beta\|_2^2 = y + 1$. However, on the $7 \times 6$ all-nonzero-row matrix
   $$B = \begin{pmatrix}
   0&1&0&1&0&1\\
   1&1&0&0&0&0\\
   0&1&0&1&0&1\\
   0&1&1&1&1&0\\
   0&1&0&0&1&0\\
   0&1&0&0&0&1\\
   0&1&1&1&0&1
   \end{pmatrix},$$
   applying column Kelmans to columns $(0, 4)$ decreases $s_7(G)$ by $0.020533$ (from $68.781994$ to $68.761461$) and decreases $\sum_{i=1}^{12} |\lambda_i - 7|$ by $0.041066$. (For $B$ with zero rows, drops are even easier to find. Likewise, row Kelmans drops $s_c$ frequently, and single-entry shifts drop $s_c$.)
2. **Stripping $-J_c$ from $M$ destroys the nuclear-norm bound.**
   Setting $N = M + \begin{pmatrix} J_c & 0 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} D_C & -B \\ -B^T & -\overline{D}_I \end{pmatrix}$, the naive triangle inequality $\|M\|_1 \le \|N\|_1 + c$ cannot prove $\|M\|_1 \le c(s+1)$ because $\|N\|_1 \le cs$ already fails on $P_4$: $\|N(P_4)\|_1 = 4\sqrt{2} \approx 5.6569 > 4 = cs$.

---

## 3. Theorem 3 (Exact Spectrum of the $P_4$-Join Family and Sharpness of $f(n)$) — PROVED

Let $H$ be any simple graph on $t - 4$ vertices ($t \ge 4$). Form $G_0(H)$ on $t$ vertices by adding four vertices $u_1, u_2, v_1, v_2$ with edges $u_1 u_2, u_1 v_2, u_2 v_1$ (an induced $P_4$), joining both $u_1$ and $u_2$ to every vertex of $H$, and adding no edges between $\{v_1, v_2\}$ and $H$. (If $H$ is a split graph, then $G_0(H)$ is a nonthreshold split graph.)

1. **Exact spectrum:** For $t \ge 5$, the Laplacian spectrum of $G_0(H)$ in strictly/weakly decreasing order is
   $$\lambda_1(M_-) > \lambda_1(M_+) > t - 2 \ge \lambda_1(H) + 2 \ge \dots \ge \lambda_{t-5}(H) + 2 \ge 2 > \lambda_2(M_+) > \lambda_2(M_-) > 0,$$
   where
   $$\lambda_{1,2}(M_-) = \frac{t \pm \sqrt{t^2 - 4t + 8}}{2}, \qquad \lambda_{1,2}(M_+) = \frac{t \pm \sqrt{t^2 - 4t}}{2}.$$
   For $t = 4$, $G_0(\varnothing) = P_4$ has spectrum $(2+\sqrt{2}, 2, 2-\sqrt{2}, 0)$.
2. **Exact deficit additivity:** For $t \ge 5$ and every $2 \le k \le t - 3$,
   $$\Delta_k(G_0(H)) = \Delta_{k-2}(H) + f(t)$$
   (with $\Delta_0(H) := 0$). For $t = 4, k = 2$, $\Delta_2(P_4) = f(4) = 2 - \sqrt{2}$.
3. **Closed-form lower bound and monotonicity:** For every $t \ge 4$ (setting $u = t - 2 \ge 2$),
   $$f(t) = \frac{8}{\bigl(u^2 + \sqrt{u^4 - 16}\bigr)\!\left(u + \frac{\sqrt{u^2+4}+\sqrt{u^2-4}}{2}\right)} > \frac{2}{(t-2)^3},$$
   $f(t)$ is strictly decreasing in $t \ge 4$, and $f(t) = \frac{2}{(t-2)^3} + O(t^{-5})$.
4. **Universal / isolated vertex extensions:** Adding $a \ge 0$ universal vertices and $q \ge 0$ isolated vertices to $G_0(H)$ produces a graph $G$ on $n = t + a + q$ vertices whose Laplacian spectrum consists of $n^a$, $(\lambda_i(G_0(H)) + a)_{i=1}^{t-1}$, and $0^{q+1}$. Whenever $2 \le k - a \le t - 3$ (or $t=4, k-a=2$), $\Delta_k(G) = \Delta_{k-a}(G_0(H)) = \Delta_{k-a-2}(H) + f(t)$. In particular, for any split graph formed by embedding a single $P_4$ between $a$ universal vertices, a threshold split graph $H$ on $t-4$ vertices, and $q$ isolated vertices, we have $t = d_{u_1} - d_{v_1} + 3 \le n$ and
   $$\delta(G) = f(d_{u_1} - d_{v_1} + 3) \ge f(n) > \frac{2}{(n-2)^3}.$$

### Proof

**(1)** Decompose $\mathbb{R}^t$ into three $L(G_0(H))$-invariant orthogonal subspaces:
- **Antisymmetric subspace** $\operatorname{span}(e_{u_1}-e_{u_2}, e_{v_1}-e_{v_2})$: On $x = \alpha(e_{u_1}-e_{u_2}) + \beta(e_{v_1}-e_{v_2})$, every $w \in H$ satisfies $(Lx)_w = -(\alpha - \alpha) = 0$. Since $d_{u_1} = t - 2$ and $d_{v_1} = 1$,
  $$(Lx)_{u_1} = (t-2)\alpha - (-\alpha) - (-\beta) = (t-1)\alpha + \beta, \qquad (Lx)_{v_1} = \beta - (-\alpha) = \alpha + \beta.$$
  Thus $L$ acts as $M_- = \begin{pmatrix} t-1 & 1 \\ 1 & 1 \end{pmatrix}$, with characteristic polynomial $\lambda^2 - t\lambda + (t-2) = 0$ and roots $\lambda_{1,2}(M_-) = \frac{t \pm \sqrt{t^2-4t+8}}{2}$.
- **$H$-local subspace** $\{ z \in \mathbb{R}^t : z_{u_1} = z_{u_2} = z_{v_1} = z_{v_2} = 0,\; \mathbf{1}_H^T z_H = 0 \}$ (dimension $t - 5$ for $t \ge 5$): Since $u_1, u_2$ are adjacent to all of $H$ and $\sum_{w \in H} z_w = 0$, $(Lz)_{u_1} = (Lz)_{u_2} = 0$ and $(Lz)_{v_1} = (Lz)_{v_2} = 0$, while for $w \in H$, $(Lz)_w = (L(H) z_H)_w + 2 z_w$. Thus $L$ acts as $L(H) + 2 I$ on $\mathbf{1}_H^\perp$, giving eigenvalues $\lambda_i(H) + 2$ ($1 \le i \le t-5$).
- **Symmetric subspace** $\{ x : x_{u_1}=x_{u_2}=\alpha,\; x_{v_1}=x_{v_2}=\beta,\; x_H = \gamma \mathbf{1}_H \}$: This 3-dimensional subspace contains $\mathbf{1}_t$ (eigenvalue $0$). On its 2-dimensional orthogonal complement $2\alpha + 2\beta + (t-4)\gamma = 0$, we have $-(t-4)\gamma = 2\alpha + 2\beta$, so
  $$(Lx)_{u_1} = (t-2)\alpha - \alpha - \beta - (t-4)\gamma = (t-1)\alpha + \beta, \qquad (Lx)_{v_1} = -\alpha + \beta.$$
  Thus $L$ acts as $M_+ = \begin{pmatrix} t-1 & 1 \\ -1 & 1 \end{pmatrix}$ in the $(\alpha, \beta)$ coordinates, with characteristic polynomial $\lambda^2 - t\lambda + t = 0$ and roots $\lambda_{1,2}(M_+) = \frac{t \pm \sqrt{t^2-4t}}{2}$.

For the ordering when $t \ge 5$: $\lambda_2(M_+) = \frac{t - \sqrt{t^2-4t}}{2} < 2 \iff t - 4 < \sqrt{t^2-4t} \iff 16 < 4t$, true for all $t \ge 5$. Hence $\lambda_1(M_+) = t - \lambda_2(M_+) > t - 2$. Also $\lambda_1(M_-) > \lambda_1(M_+)$ and $\lambda_2(M_-) < \lambda_2(M_+)$ since $t^2-4t+8 > t^2-4t$, and $0 \le \lambda_i(H) \le t - 4$ gives $2 \le \lambda_i(H) + 2 \le t - 2$.

**(2)** Since $m(G_0(H)) = m(H) + 2(t-4) + 3 = m(H) + 2t - 5$ and $\binom{k+1}{2} - \binom{k-1}{2} = 2k - 1$, while for $2 \le k \le t-3$ we have $s_k(G_0(H)) = \lambda_1(M_-) + \lambda_1(M_+) + s_{k-2}(H) + 2(k-2)$, subtracting yields
$$\Delta_k(G_0(H)) = \Delta_{k-2}(H) + (2t - 5) + (2k - 1) - (2k - 4) - \left(t + \frac{\sqrt{t^2-4t+8} + \sqrt{t^2-4t}}{2}\right) = \Delta_{k-2}(H) + f(t).$$

**(3)** Set $u = t - 2 \ge 2$ and $g(u) = \frac{\sqrt{u^2+4}+\sqrt{u^2-4}}{2}$. Then $g(u)^2 = \frac{u^2 + \sqrt{u^4 - 16}}{2} < u^2$, so $g(u) < u$ and
$$f(t) = u - g(u) = \frac{u^2 - g(u)^2}{u + g(u)} = \frac{u^2 - \sqrt{u^4-16}}{2(u+g(u))} = \frac{8}{\bigl(u^2 + \sqrt{u^4-16}\bigr)(u + g(u))}.$$
Since $\sqrt{u^4-16} < u^2$ and $g(u) < u$, the denominator is strictly less than $(2u^2)(2u) = 4u^3$, giving $f(t) > 2/u^3 = 2/(t-2)^3$. Moreover, both factors in the denominator are strictly increasing in $u \ge 2$, so $f(t)$ is strictly decreasing in $t \ge 4$.

**(4)** Adding a universal vertex to a graph on $n'$ vertices adds $n'$ edges, raises each of the $n'-1$ nonzero Laplacian eigenvalues by $1$, and appends eigenvalue $n'+1$; thus for $1 \le k \le n'$, $\Delta_k$ changes by $n' + k - ((n'+1) + (k-1)) = 0$. Adding an isolated vertex preserves $m$, nonzero eigenvalues, and $\Delta_k$ for all $k \le n'$. In $G$, $d_{u_1} = t - 2 + a$ and $d_{v_1} = 1 + a$, so $t = d_{u_1} - d_{v_1} + 3 \le n$. $\square$

*Remark:* All six certified strict nonthreshold cases in `../certified.json` ($n = 11, \dots, 16$) belong to this exact family with $t = n$ and $H$ a tight threshold split graph, matching $f(n)$ to $5.33 \times 10^{-14}$ in [verify.py](/Users/piousvir/Documents/math/five/01-brouwer/agy-compress/verify.py).

---

## 4. Theorem 4 (Exact Ky Fan Block Identity & Schur Complement Reformulation) — PROVED

Let $G = (C, I; B)$ be a split graph with $|C| = c \ge 1$, $|I| = s \ge 1$, $n = c + s$.

1. **Ky Fan block identity:** For any rank-$c$ orthogonal projection $P = \begin{pmatrix} I_c - Q & R \\ R^T & S \end{pmatrix}$ satisfying $P \mathbf{1}_n = 0$ (which always holds for a top-$c$ spectral projection of $L(G)$ since $L \mathbf{1}_n = 0$ and $c \le n-1$),
   $$m + \binom{c+1}{2} - \operatorname{tr}(L(G) P) = \operatorname{tr}(D_C Q) + \operatorname{tr}(\overline{D}_I S) + 2\operatorname{tr}(B^T R) + \mathbf{1}_s^T S \mathbf{1}_s.$$
2. **Schur complement inertia identity:** For every $\mu > 0$, $\overline{D}_I + \mu I_s \succ 0$ is diagonal, and the number of eigenvalues of $M = L(G) - c I_n$ strictly greater than $\mu$ equals the number of positive eigenvalues of
   $$S(\mu) := D_C - J_c - \mu I_c + B(\overline{D}_I + \mu I_s)^{-1} B^T.$$
   In particular, $\sum_{i : \lambda_i > c} (\lambda_i(G) - c) = \int_0^\infty n_+(S(\mu))\, d\mu$.

### Proof

**(1)** Since $\operatorname{tr}(P) = c$, we have $\operatorname{tr}(Q) = \operatorname{tr}(S) =: t$. Expand $\operatorname{tr}(L(G) P)$ using $L_{CC} = c I_c - J_c + D_C$ and $\operatorname{tr}(L_{CC}) = c^2 - c + e(B)$:
$$\operatorname{tr}(L(G) P) = c^2 - c + e(B) - c t + \mathbf{1}_c^T Q \mathbf{1}_c - \operatorname{tr}(D_C Q) - 2\operatorname{tr}(B^T R) + \operatorname{tr}(D_I S).$$
Subtracting from $m + \binom{c+1}{2} = c^2 + e(B)$ and using $c t - \operatorname{tr}(D_I S) = \operatorname{tr}(\overline{D}_I S)$ yields
$$m + \binom{c+1}{2} - \operatorname{tr}(L(G) P) = (c - \mathbf{1}_c^T Q \mathbf{1}_c) + \operatorname{tr}(D_C Q) + \operatorname{tr}(\overline{D}_I S) + 2\operatorname{tr}(B^T R).$$
Finally, $P \mathbf{1}_n = 0$ gives $(I_c - Q)\mathbf{1}_c + R\mathbf{1}_s = 0$ and $R^T \mathbf{1}_c + S\mathbf{1}_s = 0$, so
$$c - \mathbf{1}_c^T Q \mathbf{1}_c = \mathbf{1}_c^T (I_c - Q)\mathbf{1}_c = -\mathbf{1}_c^T R \mathbf{1}_s = \mathbf{1}_s^T S \mathbf{1}_s.$$

**(2)** Since $M - \mu I_n = \begin{pmatrix} D_C - J_c - \mu I_c & -B \\ -B^T & -(\overline{D}_I + \mu I_s) \end{pmatrix}$ and $-(\overline{D}_I + \mu I_s) \prec 0$ has inertia $(0, 0, s)$, Haynsworth's inertia additivity gives $n_+(M - \mu I_n) = n_+(S(\mu))$ for every $\mu > 0$. $\square$

---

## 5. Clearly Isolated Unproved Steps and Obstructions

Everything in Sections 1–4 is rigorously proved and numerically checked in [verify.py](/Users/piousvir/Documents/math/five/01-brouwer/agy-compress/verify.py). The following two core targets remain **UNPROVED**:

1. **Unproved Step A (Self-contained nuclear-norm bound):** Prove that for every split graph $G = (C, I; B)$ with $|C| = c, |I| = s$,
   $$\delta(G) \ge 0, \qquad \text{equivalently } \|L(G) - c I_n\|_1 \le c(s+1) \iff \sum_{i=1}^{n-1} |\lambda_i(G) - c| \le cs.$$
   (Numerically verified over 4,000+10,000 random split graphs with zero violations, max excess $\le 10^{-13}$. Note that by Theorem 1(3), this single inequality is stronger than and immediately implies Brouwer's conjecture for all split graphs and all $k$, and gives $\Delta_k(G) \ge 1$ whenever $k \notin \{c-1, c\}$.)

2. **Unproved Step B (Quantitative lower bound for nonthreshold split graphs):** Prove that for every **nonthreshold** split graph $G$ on $n \ge 4$ vertices,
   $$\delta(G) \ge f(n) = n - 2 - \frac{\sqrt{n^2 - 4n + 8} + \sqrt{n^2 - 4n}}{2} > \frac{2}{(n-2)^3}$$
   (or even a weaker robust bound $\delta(G) \ge \kappa n^{-C}$ for explicit $\kappa, C > 0$). By Theorem 3, $f(n)$ is attained for every $n \ge 4$.

### Summary of Technical Obstructions Found

- **Frobenius-to-$L_1$ gap:** Theorem 2(3) gives a clean integer $L_2^2$ gap of at least $2$ between $G$ and its Ferrers compression $G^*$. However, in the extremal family $G_0(H)$ with $u = n - 2$, this $L_2^2$ gap of $2$ is absorbed mostly by moving the bottom shifted pair from $(-2, 0)$ to $(-1 \mp 1/u + 1/u^3)$, while the top shifted pair moves nearly antisymmetrically from $(u-1, u-1)$ to $(u-1 \pm 1/u - 1/u^3)$, leaving an $L_1$ deficit of only $2f(n) \sim 4/u^3$. Any successful proof via Theorem 2 must therefore exploit the spectral *sign cancellation* at $c$, not a naive norm comparison.
- **Non-monotonicity of local bipartite compression:** Column Kelmans is *not* monotone for $s_c(G)$ even when $B$ has no zero rows (explicit $7 \times 6$ counterexample in Section 2). Thus an inductive proof by compressing an arbitrary incomparable pair of columns cannot work directly on $s_c(G)$ without an auxiliary invariant or a global choice of compression order.
- **Sign of the cross term in Theorem 4(1):** In $\Delta_c(G) = \operatorname{tr}(D_C Q) + \operatorname{tr}(\overline{D}_I S) + 2\operatorname{tr}(B^T R) + \mathbf{1}_s^T S \mathbf{1}_s$, the cross term $2\operatorname{tr}(B^T R)$ can be negative (even on $K_c \vee \overline{K}_s$ it equals $-2cs/n$, canceling $\operatorname{tr}(D_C Q) + \mathbf{1}_s^T S \mathbf{1}_s = 2cs/n$ exactly). Bounding it requires coupling the CS decomposition $(Q, R, S)$ to the matrix $B$ beyond Cauchy–Schwarz.
- **Blow-up of the Schur complement at $\mu \to 0^+$:** $\operatorname{tr}(B(\overline{D}_I + \mu I_s)^{-1} B^T) = \sum_{j=1}^s \frac{q_j}{c - q_j + \mu}$ grows as $c/\mu$ when columns have $q_j = c$, so naive trace bounds on $S(\mu)$ lose precision precisely in the near-extremal regime where many columns of $B$ are all-ones.
