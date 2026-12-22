# Independent Review of Brouwer Phase 2 Argument

**Verdict:** The core algebraic identity and prefix Grone–Merris lower bound $\Delta \ge \sum_{i<j} c_{ij}^2$ are **completely valid**. In the $\Delta < 1/81$ split-graph deduction, the claim *"if two [bad low edges] share a vertex, only a minimum-$d$ endpoint can be shared"* is **unnecessarily weak (and by itself insufficient)**—in fact, **no vertex at all can be shared** between two low edges (nor between two high nonedges), so $G$ is indeed forced to be a split graph. Furthermore, the threshold $1/81 \approx 0.012346$ can be substantially improved:
1. Within the same $\max |c_{ij}| < \delta$ High/Low proof: best constant is **$\Delta < \left(\frac{5 - 2\sqrt{3}}{13}\right)^2 = \frac{37 - 20\sqrt{3}}{169} \approx 0.0139585$**.
2. Using a 2-pair Cauchy–Schwarz refinement of the High/Low proof (which is shorter and eliminates the minimum-$d$ sharing issue directly): best constant is **$\Delta < \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932$** ($> 1/24$, $3.47\times$ larger than $1/81$).
3. Bypassing High/Low via Földes–Hammer ($2K_2, C_4, C_5$ induced subgraphs) and exact SymPy-certified dual linear bounds on $0 \preceq P|_S \preceq I$: **$\Delta < 0.1215439$** (in particular $\Delta \le \frac{3}{25} = 0.12$, nearly $10\times$ larger than $1/81$), with the sharp limit of $0 \preceq P|_S \preceq I$ on $2K_2$/$C_4$ being $\approx 0.1240058$.

---

## 1. Independent Verification of Definitions & Projector Identity

Let $G = (V, E)$ be a simple graph on $n$ vertices with $m = |E|$ edges, Laplacian $L = D - A$, and eigenvalues $\mu_1 \ge \dots \ge \mu_{n-1} \ge \mu_n = 0$. Fix $1 \le k < n$, and let $s_k = \sum_{i=1}^k \mu_i$.

1. **Centered orthogonal projection $P$ (degenerate-eigenvalue caveat):**
   Since $L \mathbf{1} = 0$ and $k \le n - 1$, restricting $L$ to $\mathbf{1}^\perp$ (dimension $n-1 \ge k$) and taking a top-$k$ eigenspace of $L|_{\mathbf{1}^\perp}$ yields an orthogonal projection $P$ ($P^2 = P = P^T$, $\operatorname{tr}(P) = k$) with $P \mathbf{1} = 0$ and $\operatorname{tr}(P L) = s_k$. Note that if $\mu_k = 0$ (when $G$ has $\ge n - k + 1$ connected components), specifying **"centered"** ($P\mathbf{1}=0$) is essential to exclude $\mathbf{1}$ from $\operatorname{im}(P)$.

2. **Formulas for $c_{ij}$:**
   Set $d_i = P_{ii}$, $a_{ij} = d_i + d_j - 2 P_{ij} = (e_i - e_j)^T P (e_i - e_j)$, $h_{ij} = |d_i - d_j|$, and $e_{ij} = \mathbf{1}_{ij \in E}$.
   Since $0 \preceq P \preceq I$, we have $0 \le a_{ij} \le \|e_i - e_j\|_2^2 = 2$.
   - On a nonedge ($e_{ij} = 0$): $|a_{ij} - 2e_{ij}| = a_{ij}$, so
     $$c_{ij} = \frac{a_{ij} - h_{ij}}{2} = \frac{d_i + d_j - |d_i - d_j|}{2} - P_{ij} = \min(d_i, d_j) - P_{ij}.$$
   - On an edge ($e_{ij} = 1$): $|a_{ij} - 2e_{ij}| = 2 - a_{ij}$, so
     $$c_{ij} = \frac{2 - a_{ij} - h_{ij}}{2} = 1 - \frac{d_i + d_j + |d_i - d_j|}{2} + P_{ij} = 1 - \max(d_i, d_j) + P_{ij}.$$
   Both formulas are **exact**.

3. **Projector identity $\Delta = m + \binom{k+1}{2} - s_k = \sum_{i<j}(c_{ij}^2 + h_{ij} c_{ij})$:**
   For every pair $i < j$:
   $$c_{ij}^2 + h_{ij} c_{ij} = c_{ij}(c_{ij} + h_{ij}) = \frac{|a_{ij} - 2e_{ij}|^2 - h_{ij}^2}{4} = \frac{a_{ij}^2 - h_{ij}^2}{4} + e_{ij}(1 - a_{ij}).$$
   Expanding the first term:
   $$\frac{a_{ij}^2 - h_{ij}^2}{4} = \frac{(d_i + d_j - 2P_{ij})^2 - (d_i - d_j)^2}{4} = d_i d_j - (d_i + d_j) P_{ij} + P_{ij}^2.$$
   Summing over all $i < j$ and using $\sum_i d_i = \operatorname{tr}(P) = k$, $\operatorname{tr}(P^2) = \operatorname{tr}(P) = k$, and $\sum_{j \ne i} P_{ij} = -P_{ii} = -d_i$ (from $P \mathbf{1} = 0$):
   - $\sum_{i<j} d_i d_j = \frac{1}{2}(k^2 - \sum_i d_i^2)$,
   - $-\sum_{i<j} (d_i + d_j) P_{ij} = -\sum_i d_i \sum_{j \ne i} P_{ij} = +\sum_i d_i^2$,
   - $\sum_{i<j} P_{ij}^2 = \frac{1}{2}(k - \sum_i d_i^2)$.
   Adding these gives $\frac{k^2 + k}{2} = \binom{k+1}{2}$. Since $\sum_{i<j} e_{ij}(1 - a_{ij}) = m - \operatorname{tr}(P L) = m - s_k$, we obtain
   $$\sum_{i<j} (c_{ij}^2 + h_{ij} c_{ij}) = \binom{k+1}{2} + m - s_k = \Delta.$$
   **Exact.**

4. **Prefix crossing sum & split Grone–Merris:**
   Order $V$ as $v_1, \dots, v_n$ with $d_{v_1} \ge \dots \ge d_{v_n}$, and for $1 \le r \le n-1$ set $S_r = \{v_1, \dots, v_r\}$, $\bar{S}_r = V \setminus S_r$, and $E_{\mathrm{cut}}(S_r) = E(S_r, \bar{S}_r)$. Telescoping $h_{v_i v_j} = \sum_{r=i}^{j-1} (d_{v_r} - d_{v_{r+1}})$ gives
   $$\sum_{i<j} h_{ij} c_{ij} = \sum_{r=1}^{n-1} (d_{v_r} - d_{v_{r+1}}) \sum_{i \in S_r, \, j \in \bar{S}_r} c_{ij}.$$
   For $i \in S_r, j \in \bar{S}_r$, we have $d_i \ge d_j$, so $c_{ij} = d_j - P_{ij}$ on nonedges and $c_{ij} = 1 - d_i + P_{ij} = (d_j - P_{ij}) + (1 - d_i - d_j + 2 P_{ij})$ on edges. Summing over $i \in S_r, j \in \bar{S}_r$:
   $$\sum_{i \in S_r, \, j \in \bar{S}_r} c_{ij} = |S_r| \sum_{j \in \bar{S}_r} d_j - \sum_{i \in S_r, \, j \in \bar{S}_r} P_{ij} + |E_{\mathrm{cut}}| - \operatorname{tr}(P L_{E_{\mathrm{cut}}}).$$
   Using $\sum_{j \in \bar{S}_r} d_j = k - \sum_{i \in S_r} d_i$ and $-\sum_{i \in S_r, j \in \bar{S}_r} P_{ij} = \sum_{i,j \in S_r} P_{ij} = \sum_{i \in S_r} d_i + 2\sum_{\{i,j\} \subset S_r} P_{ij}$ (again from $P\mathbf{1}=0$), together with $\operatorname{tr}(P L_{K_{S_r}}) = (|S_r|-1)\sum_{i \in S_r} d_i - 2\sum_{\{i,j\}\subset S_r} P_{ij}$, gives
   $$|S_r| \sum_{j \in \bar{S}_r} d_j - \sum_{i \in S_r, \, j \in \bar{S}_r} P_{ij} = |S_r| k - \operatorname{tr}(P L_{K_{S_r}}).$$
   With $H$ the split graph having clique $S_r$, independent set $\bar{S}_r$, and crossing edges $E_{\mathrm{cut}}$, $L_H = L_{K_{S_r}} + L_{E_{\mathrm{cut}}}$, so
   $$\sum_{i \in S_r, \, j \in \bar{S}_r} c_{ij} = |S_r| k + |E_{\mathrm{cut}}| - \operatorname{tr}(P L_H).$$
   By Ky Fan's principle, $\operatorname{tr}(P L_H) \le s_k(H)$. By Bai's theorem (2011, proving the Grone–Merris conjecture for all graphs), $s_k(H) \le \sum_{j=1}^k d^*_j(H)$, where $d^*_j(H) = |\{v \in V : \deg_H(v) \ge j\}|$. Splitting $V = S_r \sqcup \bar{S}_r$ and noting $\bar{S}_r$ is independent in $H$:
   $$\sum_{j=1}^k d^*_j(H) = \sum_{j=1}^k |\{v \in S_r : \deg_H(v) \ge j\}| + \sum_{j=1}^k |\{v \in \bar{S}_r : \deg_H(v) \ge j\}| \le k|S_r| + \sum_{v \in \bar{S}_r} \deg_H(v) = |S_r| k + |E_{\mathrm{cut}}|.$$
   Hence $\sum_{i \in S_r, j \in \bar{S}_r} c_{ij} \ge 0$ for every prefix $S_r$, so $\sum_{i<j} h_{ij} c_{ij} \ge 0$ and $\Delta \ge \sum_{i<j} c_{ij}^2$.
   **Exhaustively checked** on all graphs for $n \le 6$ and all $1 \le k < n$ via [verify_phase2.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/verify_phase2.py) (max violation $< 1.1 \times 10^{-14}$).

---

## 2. Audit of the $\Delta < 1/81$ Argument and Fix for Shared Endpoints

Partition $V$ into $\mathrm{High} = \{v : d_v > 1/2\}$ and $\mathrm{Low} = \{v : d_v \le 1/2\}$. When $\Delta < 1/81$, every pair satisfies $|c_{ij}| < 1/9$.

- **Single low edge $uv$ ($d_v \le d_u \le 1/2$):**
  Since $0 \preceq P$, $P_{uv}^2 \le d_u d_v \le d_u^2 \implies P_{uv} \ge -d_u$, so $1 - 2 d_u \le c_{uv} < 1/9 \implies d_u > 4/9$.
  Also $P_{uv} = c_{uv} - (1 - d_u) < 1/9 - 1/2 = -7/18$.
  From $(P^2)_{uu} = P_{uu} = d_u$, $\sum_{w \ne u} P_{uw}^2 = d_u(1 - d_u) \le 1/4$, so for all $w \ne u, v$,
  $$|P_{uw}| < \sqrt{\frac{1}{4} - \left(\frac{7}{18}\right)^2} = \frac{2\sqrt{2}}{9} < \frac{1}{3}.$$
  Hence $u$ is adjacent to all $w \in \mathrm{High}$ (otherwise $c_{uw} = d_u - P_{uw} > 4/9 - 1/3 = 1/9$) and nonadjacent to all $w \in \mathrm{Low}\setminus\{u,v\}$ (otherwise $c_{uw} = 1 - \max(d_u, d_w) + P_{uw} > 1/2 - 1/3 = 1/6 > 1/9$). **Verified.**

- **Fix for *"If two share a vertex, only a minimum-$d$ endpoint can be shared"*:**
  The prompt stops at applying $(P^2)_{uu} = d_u$ to the max-$d$ endpoint $u$. However, the **exact same bound applies to the min-$d$ endpoint $v$**: since $d_v \le 1/2$, we still have $\sum_{w \ne v} P_{vw}^2 = d_v(1 - d_v) \le 1/4$ and $P_{vu}^2 = P_{uv}^2 > (7/18)^2$, so for **every** $w \notin \{u, v\}$,
  $$|P_{vw}| < \frac{2\sqrt{2}}{9} < \frac{1}{3}.$$
  If $vw \in E$ for any $w \in \mathrm{Low}\setminus\{u, v\}$, then $\max(d_v, d_w) \le 1/2$ forces
  $$c_{vw} = 1 - \max(d_v, d_w) + P_{vw} > \frac{1}{2} - \frac{1}{3} = \frac{1}{6} > \frac{1}{9},$$
  contradicting $|c_{vw}| < 1/9$. (Notice $d_v > 4/9$ is *not* needed to forbid another Low edge incident to $v$, only $d_v \le 1/2$!)
  Therefore, **no two low edges can share any vertex**. Combined with the impossibility of two disjoint low edges ($u_1 u_2 \notin E \implies c_{u_1 u_2} > 4/9 - 1/3 = 1/9$), there is **at most one low edge $uv$** ($d_v \le d_u \le 1/2$).

- **High nonedge & dual high case:**
  For a high nonedge $xy$ ($1/2 < d_x \le d_y$), $I - P \succeq 0 \implies P_{xy} \le 1 - d_x$, so $2d_x - 1 \le c_{xy} < 1/9 \implies d_x < 5/9$, and $P_{xy} = d_x - c_{xy} > 7/18$. By the same row-norm bound on **both** $x$ and $y$, $|P_{xw}|, |P_{yw}| < \frac{2\sqrt{2}}{9} < 1/3$ for all $w \notin \{x, y\}$. Thus:
  - $x$ is nonadjacent to all $w \in \mathrm{Low}$ (otherwise $c_{xw} = 1 - d_x + P_{xw} > 4/9 - 1/3 = 1/9$), so low edges and high nonedges cannot coexist.
  - Neither $x$ nor $y$ can belong to another high nonedge $zw$ ($w \in \mathrm{High}\setminus\{x,y\}$), as $c_{zw} = \min(d_z, d_w) - P_{zw} > 1/2 - 1/3 = 1/6 > 1/9$.
  - Two disjoint high nonedges $x_1 y_1, x_2 y_2$ are impossible: $x_1 x_2$ cannot be a nonedge (above) and cannot be an edge ($c_{x_1 x_2} = 1 - \max(d_{x_1}, d_{x_2}) + P_{x_1 x_2} > 4/9 - 1/3 = 1/9$).
  Hence there is **at most one high nonedge**.

- **Split conclusion:**
  - If no low edge and no high nonedge: $(\mathrm{High}, \mathrm{Low})$ is a split partition.
  - If unique low edge $uv$ ($d_v \le d_u \le 1/2$): $(\mathrm{High} \cup \{u\}, \mathrm{Low} \setminus \{u\})$ is a split partition.
  - If unique high nonedge $xy$ ($1/2 < d_x \le d_y$): $(\mathrm{High} \setminus \{x\}, \mathrm{Low} \cup \{x\})$ is a split partition.

---

## 3. Seeking the Best Constant

### Level 1: Optimal constant for the $\max |c_{ij}| < \delta$ High/Low proof
Replacing $1/9$ by $\delta \in (0, 1/2)$ gives $d_u > (1-\delta)/2$, $d_x < (1+\delta)/2$, and $|P_{zw}| < \sqrt{1/4 - (1/2 - \delta)^2} = \sqrt{\delta - \delta^2}$. The tightest inequalities are $\frac{1-\delta}{2} - \sqrt{\delta - \delta^2} \ge \delta$, i.e. $13\delta^2 - 10\delta + 1 \ge 0$ with $\delta < 1/3$, giving
$$\delta_{\max} = \frac{5 - 2\sqrt{3}}{13} \approx 0.1181460, \qquad \Delta < \delta_{\max}^2 = \frac{37 - 20\sqrt{3}}{169} \approx 0.0139585.$$

### Level 2: 2-Pair Cauchy–Schwarz Improvement in the High/Low Proof ($\Delta < \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932$)
Instead of bounding $\max |c_{ij}|$ pair-by-pair, every obstruction in the High/Low proof produces two pairs $\{a, b\}, \{a, c\}$ sharing a vertex $a$. Since $(P^2)_{aa} = d_a$, we have $P_{ab}^2 + P_{ac}^2 \le d_a(1 - d_a) \le 1/4$, so for any signs $\sigma_1, \sigma_2 \in \{\pm 1\}$:
$$|\sigma_1 P_{ab} + \sigma_2 P_{ac}| \le \sqrt{2(P_{ab}^2 + P_{ac}^2)} \le \frac{1}{\sqrt{2}}.$$
Whenever $c_{ab} + c_{ac} \ge 1 + \sigma_1 P_{ab} + \sigma_2 P_{ac}$, it follows that $c_{ab} + c_{ac} \ge 1 - \frac{1}{\sqrt{2}} > 0$ and therefore
$$\Delta \ge \sum_{i<j} c_{ij}^2 \ge c_{ab}^2 + c_{ac}^2 \ge \frac{1}{2}(c_{ab} + c_{ac})^2 \ge \frac{1}{2}\left(1 - \frac{1}{\sqrt{2}}\right)^2 = \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932.$$
This applies uniformly to every case:
1. Low edge $uv$ ($d_v \le d_u \le 1/2$), $uw \notin E$ ($w \in \mathrm{High}$): $c_{uv} + c_{uw} = (1 - d_u + P_{uv}) + (d_u - P_{uw}) = 1 + P_{uv} - P_{uw}$.
2. Two low edges $ab, ac \in E$ ($a, b, c \in \mathrm{Low}$): $c_{ab} + c_{ac} \ge (1/2 + P_{ab}) + (1/2 + P_{ac}) = 1 + P_{ab} + P_{ac}$.
3. Two disjoint low edges $u_1 v_1, u_2 v_2$ ($d_{v_1} \le d_{u_1} \le d_{u_2} \le 1/2$, $d_{v_2} \le d_{u_2}$): if $u_1 u_2 \in E$ use (2); if $u_1 u_2 \notin E$, $c_{u_1 v_1} + c_{u_1 u_2} = (1 - d_{u_1} + P_{u_1 v_1}) + (d_{u_1} - P_{u_1 u_2}) = 1 + P_{u_1 v_1} - P_{u_1 u_2}$.
4. High nonedge $xy$ ($1/2 < d_x \le d_y$), $xw \in E$ ($w \in \mathrm{Low}$): $c_{xy} + c_{xw} = (d_x - P_{xy}) + (1 - d_x + P_{xw}) = 1 - P_{xy} + P_{xw}$.
5. Two high nonedges $ab, ac \notin E$ ($a, b, c \in \mathrm{High}$): $c_{ab} + c_{ac} > (1/2 - P_{ab}) + (1/2 - P_{ac}) = 1 - P_{ab} - P_{ac}$.
6. Two disjoint high nonedges $x_1 y_1, x_2 y_2$ ($1/2 < d_{x_2} \le d_{x_1} \le d_{y_1}$, $d_{x_2} \le d_{y_2}$): if $x_1 x_2 \notin E$ use (5); if $x_1 x_2 \in E$, $c_{x_1 y_1} + c_{x_1 x_2} = (d_{x_1} - P_{x_1 y_1}) + (1 - d_{x_1} + P_{x_1 x_2}) = 1 - P_{x_1 y_1} + P_{x_1 x_2}$.
7. Both low edge $uv$ ($d_v \le d_u \le 1/2$) and high nonedge $xy$ ($1/2 < d_x \le d_y$): either $ux \notin E$ (use (1)) or $ux \in E$ (use (4)).

Thus **$\Delta < \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932$** forces $G$ to be split, and this constant is tight for the 2-pair High/Low inequality (equality in (1) at $d_u = 1/2$, $P_{uv} = -\frac{\sqrt{2}}{4}$, $P_{uw} = \frac{\sqrt{2}}{4}$, and in (2) on $P_3$ in $\mathrm{Low}$ with rank-1 $Q$ at $d = (1/4, 1/2, 1/4)$).

### Level 3: Best Constant via Földes–Hammer ($2K_2, C_4, C_5$) ($\Delta < 0.1215439$)
By the Földes–Hammer theorem (1977), a graph $G$ is split iff it contains no induced $2K_2$, $C_4$, or $C_5$. If $S \subseteq V$ induces $F \in \{2K_2, C_4, C_5\}$, then $Q := P[S]$ satisfies $0 \preceq Q \preceq I$ and $\Delta \ge \sum_{i<j \in S} c_{ij}^2$.
- **Exact complementation invariance:** Under $(A, Q) \mapsto (\bar{A}, I - Q)$, $\bar{d}_i = 1 - d_i$ and $\bar{Q}_{ij} = -Q_{ij}$, so every $c_{ij}$ is unchanged ($\min(1-d_i, 1-d_j) + Q_{ij} = 1 - \max(d_i, d_j) + Q_{ij}$). Since $C_4 = \overline{2K_2}$, any lower bound on $\sum c_{ij}^2$ over $0 \preceq Q \preceq I$ for $2K_2$ holds identically for $C_4$.
- **Exact SymPy-certified linear dual bounds** (verified in [sympy_verify_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/sympy_verify_forbidden.py)):
  For each symmetry orbit of vertex orderings $d_{\pi(0)} \le \dots \le d_{\pi(|S|-1)}$, choosing integer weights $w \ge 0$ gives $w^T c(Q) = \gamma + \operatorname{tr}(C Q) \ge \gamma + \sum_{\lambda_i(C) < 0} \lambda_i(C) =: M > 0$, hence $\sum c_{ij}^2 \ge M^2 / \|w\|_2^2$:
  - **$2K_2$ (and $C_4$), 3 orbits** (edges $01, 23$; pair order $(01,02,03,12,13,23)$):
    - $(0,1,2,3)$ with $w=(3,1,1,2,2,0)$: $\sum c^2 \ge 0.2024860190$.
    - $(0,2,1,3)$ with $w=(3,1,1,0,3,1)$: $\sum c^2 \ge 0.1477373768$.
    - $(0,2,3,1)$ with $w=(2,1,1,3,6,5)$: $\sum c^2 \ge 0.1215439713$.
  - **$C_5$, all 12 dihedral orbits**: $\{0,1\}$-weights certify $\sum c^2 \ge 0.2090310241$ across all 12 orbits.
  Hence **$\Delta < 0.1215439$** (e.g. $\Delta \le \frac{3}{25} = 0.12$) already forces $G$ to be split!
- **Sharp limit of $0 \preceq P[S] \preceq I$:** Numerical optimization ([bound_for_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/bound_for_forbidden.py), [inspect_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/inspect_forbidden.py)) gives
  $$\min_{0 \preceq Q \preceq I} \sum_{i<j} c_{ij}^2(2K_2, Q) = \min_{0 \preceq Q \preceq I} \sum_{i<j} c_{ij}^2(C_4, Q) \approx 0.124005829, \qquad \min_{0 \preceq Q \preceq I} \sum_{i<j} c_{ij}^2(C_5, Q) \approx 0.292609788.$$
  (Note that on actual non-split graphs $n \le 6$, the minimum observed $\Delta$ is $3 - \sqrt{5} \approx 0.763932$ at $C_5, k=2$, and minimum observed $\sum c_{ij}^2$ is $\approx 0.511997$; see [scan_nonsplit.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/scan_nonsplit.py).)

---

## 4. Verification Artifacts Created

All created files reside exclusively in `/Users/piousvir/Documents/math/five/01-brouwer/agy-review/`:
- [REVIEW.md](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/REVIEW.md) — this report.
- [verify_phase2.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/verify_phase2.py) — exhaustive $n \le 6$ check of projector identity, prefix crossing sum identity/nonnegativity, and pairwise optimization.
- [scan_nonsplit.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/scan_nonsplit.py) — exhaustive $n \le 6$ scan of $\Delta$ and $\sum c^2$ on non-split graphs.
- [bound_for_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/bound_for_forbidden.py) & [inspect_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/inspect_forbidden.py) — minimization of $\sum c^2$ over $0 \preceq Q \preceq I$ on $2K_2, C_4, C_5$.
- [check_refined_bounds.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/check_refined_bounds.py), [find_certificates.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/find_certificates.py), [dual_2k2.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/dual_2k2.py), [certify_2k2_c5.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/certify_2k2_c5.py), [check_all_orbits.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/check_all_orbits.py), [find_exact_certs.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/find_exact_certs.py) — dual certificate search across orbits.
- [sympy_verify_forbidden.py](file:///Users/piousvir/Documents/math/five/01-brouwer/agy-review/sympy_verify_forbidden.py) — exact symbolic SymPy verification of the 3 $2K_2$/$C_4$ and 12 $C_5$ dual bounds yielding $\Delta < 0.1215439$.
