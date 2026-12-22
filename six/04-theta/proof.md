# Random circulants, with either value of the antipodal bit

Let $G$ be a finite abelian group of order $n$. Partition $G\setminus\{0\}$ into classes $[s]=\{s,-s\}$. Independently include each class with probability $1/2$ in a set $D$, and join $i,j$ if $i-j\in D$. Write $\Theta$ for the Lovász number of this graph, $R=\Theta/\sqrt n$ and $L=\log n$. Expectations below use the uniform signs unless conditioned otherwise.

**Theorem.** For cyclic groups of every order tending to infinity, for each fixed $0<\alpha<2/3$, $A>0$ and $1\le p<\infty$,
$$
 \Pr(|R-1|>2 L^{-\alpha})=O_{\alpha,A}(L^{-A}),\qquad
 \|R-1\|_{L^p}=O_{\alpha,p}(L^{-\alpha}).
$$
In particular $1\le \mathbb E R\le 1+O_\alpha(L^{-2\alpha})$. Both probability and $L^p$ bounds persist under arbitrary prescriptions of at most $C\log\log n$ distinct bits, with constants also depending on $C$. This includes either value of the distance $n/2$ when $n$ is even. The conditional mean is $1+O_{\alpha,C}(L^{-\alpha})$. These are asymptotic bounds. The constants are independent of the chosen distances.

The proof gives the same conclusions for finite abelian groups with $|G[2]|\le n^{1-\delta}$ for any fixed $\delta>0$, with constants allowed to depend on $\delta$, and for elementary abelian 2-groups. Here $G[2]=\{s:2s=0\}$. The cyclic case has $|G[2]|\le 2$.

**Uniform strengthening.** The [simultaneous perturbation argument](changes.md) gives the probability and $L^p$ bounds for the maximum deviation over all changes to at most $(\log n)^C$ bits, even if chosen after observing the graph. It implies the conditional result for the same larger number of prescribed bits.

**Attribution.** The unrestricted cyclic limit is [Conjecture 18](https://arxiv.org/abs/2603.29571). The smoothing and tree construction come from [Chen et al.](https://arxiv.org/abs/2610.22971), and the all-order cyclic limit is already stated and proved in [Jin, Theorem 1 and §3](https://aixiv.online/pdf/2611.02472). We use their approach. A truncation by total tree size lets us test the nonlinearity directly against Hermite products, with no independent bound on their number of factors. We give the estimates below to justify a varying smoothing parameter, the conditional bound and the group extension. The proof uses a rank comparison for signed matchings, and a one-frequency estimate suffices in the transfer step. We make no claim of priority.

## 1. Finite LP check

[exact_lp.py](exact_lp.py) verifies [1,338 intervals](lp-results.json) against [the stored integer vectors](lp-vectors.jsonl.gz). It covers every distance set for $3\le n\le16$ and sampled complementary pairs at larger orders, including paired flips of the antipode. Run **python3 exact_lp.py** from this directory, or add **--generate** with SciPy installed to recompute the proposed vectors.

In the cyclic case the normalized matrix is $X_{ij}=x_{i-j}/n$ where $x_0=1$, $x_s=x_{-s}$ and $x_s=0$ on $D$. Positive semidefiniteness is equivalent to nonnegativity of all Fourier coefficients. The objective is $\sum_s x_s$. The checker uses a rational enclosure for $\pi$ from Machin's identity and alternating series. For an angle in $[0,\pi]$ the degree-37 cosine Taylor polynomial equals the degree-36 polynomial and its remainder is at most $4^{38}/38!$. Including the angle error and rounding down gives a cosine error at most $2\cdot10^{-16}$. For a two-element class both contributions count. For the antipode there is only one. The checker increases the diagonal to cancel any worst-case negative Fourier residual and renormalizes. If $a,b>0$ are feasible values for a graph and its complement, then $a\le\Theta\le n/b$ by the next section. No numerical LP optimality assumption enters.

## 2. A deterministic pair of positive vectors

Use the real symmetric SDP maximizing $\langle\mathbf1\mathbf1^T,X\rangle$ over positive semidefinite $X$ of trace one, zero on all edges. Averaging translates preserves feasibility and objective. Write $F$ for the character table with rows indexed by characters, $F_{ks}=\overline{k(s)}$, and $y=Fx/n$. Then $F^*F=nI$. The eigenvalues of a translate-invariant matrix are the entries of $y$. Thus
$$
 \Theta=n\max y_0,\qquad y\ge0,\quad y\text{ real and even},\quad
 \sum_k y_k=1,\qquad P_D y=0,
$$
where $0$ on the dual group denotes the trivial character, and $P_B=F\operatorname{diag}(1_B)F^*/n$. Indeed $x=F^*y$. With $N=G\setminus(\{0\}\cup D)$,
$$
 I=P_D+P_N+\Pi,\qquad \Pi=\mathbf1\mathbf1^T/n,\qquad
 K=P_N-P_D,\qquad K^2=I-\Pi.
$$
These are three mutually orthogonal projections in the first sum. They preserve the real even subspace. Any feasible vectors for complementary programs have inner product $1/n$, since only their constant projections contribute. Nonnegativity implies $\Theta(D)\Theta(N)\le n$.

Fix $0<\tau\le1$. Use weights $w_0=1,\ w_k=\tau/n$ elsewhere, with $\omega=\sum w_k$. Minimize
$$
 (\sum p_k)^2/(2n)-\sum w_k\log p_k
$$
over positive real even $p\in\ker P_D$. The constant vector is feasible, the quadratic dominates logarithms at infinity on the positive orthant, and the barrier diverges at every bounded boundary point. At the minimum write $q_k=w_k/p_k$. Stationarity on the even kernel implies $q-(\sum p_k)\mathbf1/n\in\operatorname{ran}P_D$, since the gradient is even. Thus $P_Nq=0$ and $\sum q_k=\sum p_k$. The identity $\langle p,q\rangle=\omega$ gives both sums equal to $\sqrt{n\omega}$. Using $p$ for the lower bound and $q$ for the upper bound gives
$$
 p_0/\sqrt\omega\ \le R\le\sqrt\omega\,p_0. \tag{1}
$$
Applying the lower bounds in both programs and letting $\tau\downarrow0$ also gives $\Theta(D)\Theta(N)=n$. The distribution of $R$ therefore equals that of $1/R$.

Put $\Phi(v)_k=\sqrt{v_k^2+4w_k}$, $f=p-q$. Then $p+q=\Phi(f)$ and $K\Phi(f)=f$. For any real even vector $v$ define $u=\Phi(v)$, $r=v-Ku$, $\zeta=n^{-1/2}\sum u_k$, $\widetilde p=(u+v)/2$ and
$$
 B=\sum w_k(\widetilde p_k/p_k+p_k/\widetilde p_k-2).
$$
Using $(u_k-v_k)\widetilde p_k=2w_k$, we get
$$
 B=\tfrac12(\langle u,p+q\rangle-\langle v,f\rangle)-2\omega
 =\sqrt\omega(\zeta-2\sqrt\omega)-\tfrac12\langle r,f\rangle .
$$
Here $Kf=(I-\Pi)(p+q)$. Also $\zeta^2-4\omega=\|v\|_2^2-\|Ku\|_2^2=2\langle v,r\rangle-\|r\|_2^2$. Dividing by $\zeta+2\sqrt\omega$ and using $\zeta\ge0$ yields
$$
 0\le B\le (\|v\|_2+\tfrac12\|f\|_2)\|r\|_2,\qquad
 |\log R|\le\tfrac12\log\omega+\tfrac12|v_0|+\sqrt B. \tag{2}
$$
Indeed $2(\cosh t-1)\ge t^2$ controls the zero-coordinate log ratio, and $\log\widetilde p_0=\operatorname{arsinh}(v_0/2)$. We will construct $v$ with an arbitrarily small inverse-logarithmic mean square residual.

## 3. A simultaneous bound for the true solution

Let $\epsilon_s$ be $+1$ on $N$, $-1$ on $D$ and $0$ at zero. These are independent fair signs indexed by nonzero inversion classes. For $b=cn/L^4$ and $\mathcal A=\{z\in\mathbb R^n:\|z\|_2\le1,\ \|z\|_1\le\sqrt b\}$ consider
$$
 W(z)=n^{-1}\sum_{s\ne0}\epsilon_s|(F^*z)_s|^2,\qquad
 d(z,z')=\|F^*(z-z')\|_\infty .
$$
Cauchy–Schwarz and Parseval give $|W(z)-W(z')|\le2d$. Grouping classes of at most two shows that the sum of squared sign coefficients in this difference is at most $8d^2/n$. Hence its two-sided tail at $t>0$ is at most $2\exp(-nt^2/(16d^2))$ for $d>0$.

For $0<h\le\sqrt b$, a net in $\mathcal A$ of radius $h$ in $d$ has log cardinality at most $C b L^2/h^2$. Take $m=\lceil C b L/h^2\rceil$ independent samples from $0,\pm\sqrt b\,e_j$ with mean $z$ (assign probability $|z_j|/\sqrt b$ to its signed vector). Hoeffding applied to real and imaginary parts at all $n$ frequencies gives positive probability that their average is within $h/2$. There are at most $(2n+1)^m$ averages. Select one point of $\mathcal A$ in each intersecting ball of radius $h/2$.

Use radii $h_j=2^{-j}\sqrt b$, starting at the zero vector and stopping at the first $h_j\le1/32$. Each adjacent pair of approximants to a given vector has distance at most $3h_j$. The probability that any such net pair has increment larger than $C_1\sqrt{b/n}L$ is at most $\sum_{j\ge1}2\exp(-c_1 4^j L^2)$ for sufficiently large $C_1$, by the tail and the net counts. The number of levels is $O(L)$. The final error is at most $1/16$. For small enough absolute $c$, telescoping gives $\sup_{\mathcal A}|W|\le1/2$. If a unit vector in $\mathcal A$ belonged to either kernel, its $|W|$ would be $1-|\sum z_k|^2/n\ge1-b/n>1/2$. Homogeneity now gives, except on probability $O(\exp(-c_2 L^2))$,
$$
 \|f\|_2\le\|p\|_2+\|q\|_2\le 2\sqrt{n\omega/b}=O(L^2). \tag{3}
$$

## 4. Character fields and rank counts

Use unordered rooted trees whose internal vertices have a positive even number of children. For $T$ let $d_T,\ell_T,a_T$ count vertices, leaves and rooted automorphisms. Give its leaves elements of $G$. Label each node by the sum $s_v$ of its descendant leaves, including itself at a leaf. Only use assignments with no zero label and no repeated inversion class. For a character $k$ put
$$
 Z_T(k)=\frac{n^{-\ell_T/2}}{\sqrt{a_T}}\sum_{\text{allowed assignments}}
       \overline{k(s_{\rm root})}\prod_{v\in T}\epsilon_{s_v}.
$$
The sum is real and even by negating all labels, and has spatial mean zero by character orthogonality. In particular $Z_\bullet=\sqrt n K e_0$. Each coordinate is homogeneous multilinear of degree $d_T$ in the independent signs. A Walsh monomial is a product of distinct signs, and $\partial_b$ deletes sign $b$ from each monomial containing it and sends the others to zero.

For trees of size at most $D$, write $B_D=\exp(CD\log(2D))$, increasing the absolute constant $C$ when necessary. Call a character regular if $2k\ne0$. In the elementary abelian 2-group case use every nontrivial character as regular. Put $\eta=|G[2]|/n$ in the first case and $\eta=1/n$ in the elementary case. The dual has the same two-torsion size as $G$ by decomposition into cyclic factors. Thus the exceptional fraction is at most $\eta$. At any character, for $Z=Z_T(k)$ and $Z'=Z_S(k)$, we claim
$$
 \mathbb EZ^2\le B_D,\quad
 \mathbb E(\partial_b Z)^2\le B_D/n,\quad
 \operatorname{Var}\left(d_T^{-1}\sum_b\partial_b Z\,\partial_b Z'\right)\le B_D/n. \tag{4}
$$
At a regular character we also claim
$$
 |\mathbb E ZZ'-1_{T\simeq S}|\le B_D(n^{-1/2}+\eta). \tag{5}
$$

**Ranks.** Rows indexed by nodes indicate descendant leaves. For any subset $A$ of nodes subtract from each chosen row all maximal strictly smaller chosen rows, using the original rows. This integer triangular transformation has determinant one. The remaining supports are disjoint, so each nonempty support gives a free independent sum in every abelian group. If $\rho(A)$ supports are nonempty there are $n^{\rho(A)}$ possible label lists, each with $n^{\ell_T-\rho(A)}$ preimages. This also computes rank over any field. For nonempty proper $A$,
$$
 \rho(A)+\rho(A^c)\ge\ell_T+1. \tag{6}
$$
Indeed the spans together contain all the leaves. If the sum were direct, every minimally dependent family would be wholly on one side, by separating any relation. Each parent together with its immediate children is minimally dependent. These families connect the entire tree.

**Sign supports.** A particular support of size $d_T$ determines an assignment up to at most $d_T!2^{d_T}$ choices, by fixing roles and signs. There are at most $n^{\ell_T}$ assignments, and at most $2d_T n^{\ell_T-1}$ using a specified class $b$. Group equal monomials, bound the square of each count by its maximum times its count, and use orthogonality. This proves the first two parts of (4).

For the variance discard the constant term, hence pairs of equal supports. The differentiated sum involves only pairs meeting in at least one class. Fix the matching of the shared roles and the relative signs. In one tree the shared nodes form a nonempty proper set $A$. Name that tree $T$ for the counting argument. Choose the other leaves first. There are at most $n^{\ell_T+\ell_S-\rho(A)}$ pairs. For any fixed symmetric difference, fix the roles and orientations of its classes. This fixes all nodes of $A^c$, leaving at most $n^{\ell_T-\rho(A^c)}$ assignments to $T$. Those labels determine every remaining role of $S$. The role and sign choices, including which derivative to take, cost at most $\exp(O(D\log(2D)))$. Each pair has weight at most $D n^{-(\ell_T+\ell_S)/2}$. The squared Walsh norm is bounded by the largest absolute coefficient times the sum of absolute coefficients. The power of $n$ in that product is $\ell_T-\rho(A)-\rho(A^c)\le-1$. Summing norms over the at most $\exp(O(D\log(2D)))$ patterns proves (4).

**Matching two entire supports.** Different sign degrees give zero. If leaf counts differ, choosing the smaller assignment first costs at most $B_Dn^{\min(\ell_T,\ell_S)}$, giving the $n^{-1/2}$ error after normalization. Assume both counts are $\ell$. In the first group regime assignments using a label in $G[2]$ cost at most $D\eta n^\ell$ before matching, and can be discarded at cost $B_D\eta$. There is then a unique choice of sign at each matched role. In the elementary case each class is a singleton and there is only one choice throughout.

Fix a role bijection and a relative sign at each role. All counts in this paragraph are for that fixed choice. If some subset has higher rank in one tree than the corresponding subset of the other, say $r>s$, there are at most $n^s$ possible lists from the lower rank side, at most $n^{\ell-r}$ assignments on the higher side for each, and the entire list of that side determines the rest of the other assignment. This costs $O(B_D/n)$ after normalization. It suffices to treat bijections preserving all ranks. A minimal dependence in either tree consists of one node and an antichain of proper descendants partitioning its leaves. This follows from the row subtraction above, since one empty support already supplies such a dependence. Its relation has coefficients $+1$ and $-1$, and the antichain sums are freely assignable.

Transport any target parent relation to its matching source circuit. Up to global sign, either all coefficients agree with the source circuit relation, or subtracting that relation after matching the highest node's coefficient forces twice a sum of a nonempty subset of the antichain sums to vanish. The latter event has proportion $\eta$ in the first regime. In the elementary case all signs agree modulo two. In the surviving cases all parent identities hold for every source assignment, with a uniquely determined target assignment. We may restore unrestricted source assignments at a cost $O(B_D(n^{-1}+\eta))$. A zero label or equality up to sign between different labels has a leaf with coefficient $\pm1$ since distinct supports are nested or disjoint. The same bijection preserves the excluded classes in the two trees.

If the target root corresponds to a proper source node, that node sum and the source root sum are independent uniform group elements, by using a leaf inside and one outside the proper subtree. The real parts of their character values have average product zero. Otherwise the root is preserved. In a nontrivial tree the unique largest minimal dependence containing the root consists of the root and **all** leaves, because no vertex has exactly one child. Thus the leaf set is preserved. The elementary case is read over $\mathbb F_2$, and the first case over $\mathbb R$ after the sign test. In either case, the support in the leaf basis of every other node must be preserved under the leaf permutation. These supports determine the rooted tree by inclusion. In the first case the root circuit fixes a common sign on all leaves and the root, and then all other signs are forced. These matches are exactly rooted isomorphisms with two global signs in the first regime and one in the elementary regime. The same count holds for one-node trees directly. At every regular $k$, the average squared real part of $k(s)$ over uniform $s$ is $1/2$ in the first regime and $1$ in the elementary regime. Thus either count gives exactly one after division by $a_T$ when $T\simeq S$. This proves (5) with no divisibility restriction on the odd part of $n$.

## 5. Comparing products by their total number of nodes

Write $e_n=n^{-1/2}+\eta$. Recall $B_D=\exp(CD\log(2D))$, with an absolute constant allowed to increase. At a fixed character $k$ let $Y_i=Z_{T_i}(k)$ range over all distinct types of size $d_i\le D$. Let $G_i$ be independent standard Gaussians, independent also of the signs. The number $q$ of types is at most $4^D$ by ordering the children and coding traversals with parentheses (using the sum of Catalan numbers through size $D$).

Call $\sum_{j=1}^s d_{i_j}$ the weight of a monomial $Q(z)=\prod_{j=1}^s z_{i_j}$, counting repetitions. Fix $0<\tau\le1$, $\phi(x)=\sqrt{x^2+4\tau}$. Consider a monomial of weight at most $2D$ and either $\psi(z)=Q(z)$ or $\psi(z)=Q(z)\phi(c\cdot z)$ with $\|c\|_2\le3$. At any regular character,
$$
 |\mathbb E\psi(Y)-\mathbb E\psi(G)|\le \tau^{-1}B_D e_n. \tag{7}
$$
At any character both absolute expectations are bounded by $\tau^{-1}B_D$. For polynomials the same bounds hold multiplied by the sum of absolute coefficients.

**Moment bookkeeping.** A sign polynomial $X$ of degree $d$ satisfies $\|X\|_{2r}\le(2r-1)^{d/2}\|X\|_2$ for integral $r\ge1$. Indeed
$$
 ((a+b)^{2r}+(a-b)^{2r})/2\le (a^2+(2r-1)b^2)^r
$$
by comparing coefficients, since the ratio $\binom{2r}{2j}/\binom rj$ is $\prod_{i=0}^{j-1}(2r-2i-1)/(2i+1)$. Apply the estimate conditionally to one sign, use the triangle inequality in $L^r$, and iterate. Each squared Walsh coefficient has been weighted by at most $(2r-1)^d$.

For any fixed flip of a sign, any convex combination of $Y$ and that flipped vector, and its interpolation $Z$ with $G$ by coefficients of absolute value at most one, (4) at size $d_i$ gives
$$
 \|Z_i\|_{2r}\le \exp(C d_i\log(2D)),\qquad 1\le r\le 20D .
$$
This uses the same law after a flip and the standard Gaussian moment bound. Also $\|c\cdot Z\|_{2r}\le B_D$ by summing over indices. The profile $\phi$ grows at most as $2+|x|$ and its first three derivatives are bounded respectively by $1,C\tau^{-1/2},C\tau^{-1}$. It follows that the value and each specified derivative of $\psi$ through order three have $L^2$ norm at most $\tau^{-1} B_D$ at such $Z$. Indeed each differentiated product has at most $(2D+1)^3$ terms. Apply Hölder to at most $2D+1$ factors in each term. The key point is to multiply the moment bounds at the individual sizes $d_i$, whose sum for the monomial is at most $2D$, **before** using $B_D$. Any additional linear factor from the undifferentiated $\phi$ contributes $B_D$ just once.

**Interpolation.** Flip a uniformly chosen one of the $b_0$ independent signs and write primes for the result. Exchangeability and homogeneity give, for any suitable $g$,
$$
 \mathbb E[Y_i g(Y)]=\frac{b_0}{4d_i}\mathbb E[(Y'_i-Y_i)(g(Y')-g(Y))].
$$
This follows from $\mathbb E[Y_i'-Y_i\mid\epsilon]=-2d_iY_i/b_0$. Let $Z_t=\sqrt t Y+\sqrt{1-t}G$. Differentiate the expectation of $\psi(Z_t)$, integrating by parts in $G$. The derivative is
$$
 (2\sqrt t)^{-1}\sum_i\mathbb E[Y_i\partial_i\psi(Z_t)]-
 \tfrac12\sum_i\mathbb E\partial_{ii}\psi(Z_t).
$$
Use the flip identity in the first term conditionally on $G$, with $g(Y)=\partial_i\psi(Z_t)$. Taylor's formula to first order, including the second term of the last display, gives
$$
 \tfrac12\sum_{i,j}\mathbb E[(\Gamma_{ij}-1_{i=j})\partial_{ij}\psi(Z_t)],
 \qquad \Gamma_{ij}=d_i^{-1}\sum_b\partial_bY_i\,\partial_bY_j,
$$
plus an integral remainder. Here $\partial_bY_i$ means deletion of a sign from its Walsh monomials. Testing the identity against $Y_j$ gives $\mathbb E\Gamma_{ij}=\mathbb EY_iY_j$. By (4) and (5), $\|\Gamma_{ij}-1_{i=j}\|_2\le B_D e_n$. Thus the displayed contribution is bounded by $\tau^{-1}B_D e_n$, absorbing $q^2$.

For a fixed flip $b$, each difference $Y_i'-Y_i=-2\epsilon_b\partial_bY_i$ has $L^6$ norm at most $B_D/\sqrt n$ by (4) and the moment bound. The Taylor remainder is bounded using Hölder with exponents $6,6,6,2$ on three differences and one third derivative, at fixed interpolation and Taylor parameters. The average over $b$ cancels $b_0$, leaving a sum over at most $n$ signs. Together with $q^3$ coordinate choices, the bound is $\sqrt t\,\tau^{-1}B_D/\sqrt n$. Integrating over $0<t<1$ proves (7), with the moment bounds justifying differentiation and the endpoint limits. This argument uses only one character at a time.

## 6. Uniform truncation as smoothing vanishes

Take one independent standard Gaussian $\gamma_T$ per tree. Write $h_j$ for the probabilists' Hermite polynomial divided by $\sqrt{j!}$. The products $\prod h_{m_T}(\gamma_T)$ form an orthonormal basis of the Gaussian $L^2$ space (finite multiindices). One can see completeness first in one variable by the exponential generating function and uniqueness of the Gaussian-weighted Fourier transform, then in finite products and by conditioning on increasing finite coordinate sets. Map every product of positive even total degree to the single variable $\gamma_{T_*}$ of the tree formed by placing a new root above $m_T$ copies of each $T$. Denote this linear isometry by $J$. Its range is orthogonal to $\gamma_\bullet$.

Let $\phi(x)=\sqrt{x^2+4\tau}$. Choose $\sigma>0$ such that for a standard Gaussian $g$,
$$
 \mathbb E\phi(\sigma g)=2\sqrt{1+\tau}.
$$
Continuity and strict monotonicity give a unique solution. Jensen applied first to the square root and then to the norm of $(\sigma |g|,2\sqrt\tau)$ gives $4\le\sigma^2\le2\pi$. Let $\beta_j$ be the Hermite coefficients of $\phi(\sigma g)$. Only even orders occur. Parseval gives $\sum_{j\ge2}\beta_j^2=\sigma^2-4$. For every fixed integer $r\ge1$, integration by parts and Parseval yield, with $(j)_r=j(j-1)\cdots(j-r+1)$,
$$
 \sum_{j\ge r}(j)_r\beta_j^2
 =\sigma^{2r}\mathbb E|\phi^{(r)}(\sigma g)|^2\le
 \begin{cases}C_1&r=1,\\ C_r\tau^{3/2-r}&r\ge2.\end{cases} \tag{8}
$$
For $r=1$ use $|\phi'|\le1$. For $r\ge2$, write $h(x)=\sqrt{x^2+4}$. Then $h''(x)=4(x^2+4)^{-3/2}$, and $h^{(r)}$ is square integrable since successive derivatives are sums of terms $C x^j(x^2+4)^{-s}$ with $2s-j\ge3$. Use $\phi(x)=\sqrt\tau\,h(x/\sqrt\tau)$, bound the density of $\sigma g$ by an absolute constant, and change variables $x=\sqrt\tau\,y$. The resulting extra factor $\sqrt\tau$ is essential.

Define
$$
 u_\bullet=2/\sigma,\qquad
 u_{T_*}=\frac{\beta_j}{\sigma}
  \sqrt{\frac{j!}{\prod m_T!}}\prod_T u_T^{m_T},
 \qquad j=\sum m_T.
$$
The squares are probabilities of unordered family trees in a branching process with offspring $X$ of law $\Pr(X=0)=4/\sigma^2$ and $\Pr(X=j)=\beta_j^2/\sigma^2$ for $j\ge2$. The multinomial factor counts orders of the children. By (8) the mean satisfies
$$
 1-\mathbb EX=\mathbb E\frac{4\tau}{\sigma^2g^2+4\tau}\ge c\sqrt\tau,
$$
using $|g|\le\sqrt\tau$ and the Gaussian density on $[-1,1]$. The expected total population is finite, so $\sum_T u_T^2=1$.

Here it matters that the dependence on $\tau$ is controlled. For total population $B_*$,
$$
 \mathbb EB_*^r\le C_r \tau^{-(3r/2-1)},\qquad r\ge1. \tag{9}
$$
For $r=1$ this is the geometric sum. For the induction truncate at a finite height and expand the $r$th power of one plus the sum of child populations. The term containing a single $r$th power has coefficient $\mathbb EX$ times the previous height's $r$th moment. All other nonconstant terms use $b\ge1$ distinct children with powers $j_i<r$ of sum $s\le r$. The coefficients are bounded by $C_r\mathbb E(X)_b$, counting the $b$ children by $\binom Xb$ and using multinomial coefficients bounded in terms of $r$. For $b\ge2$ this costs $C_r\tau^{3/2-b}$ by (8). Independence, the induction bounds for the children and division by $1-\mathbb EX$ give an exponent of $1/\tau$ at most
$$
 b-3/2+\sum_i(3j_i/2-1)+1/2=3s/2-1\le3r/2-1 .
$$
For $b=1$ the coefficient is bounded, $s\le r-1$, and the exponent is at most $3s/2-1+1/2$. The constant term costs at most $C_r\tau^{-1/2}$. Summing the geometric recurrence and letting the height increase proves (9).

Set $H=\sigma\sum_T u_T\gamma_T$, and let $H_D$ retain only trees with at most $D$ nodes. The Hermite generating function gives
$$
 H=2\gamma_\bullet+J(\phi(H)-\mathbb E\phi(H)),\qquad
 \mathbb E|H-H_D|^2\le C_r (D\tau^{3/2})^{-r}. \tag{10}
$$
For the identity, $h_j(\sum u_T\gamma_T)$ has coefficients $\sqrt{j!/\prod m_T!}\prod u_T^{m_T}$ at the products of total degree $j$. Normalize finite truncations of $u$ to norm one and pass to the limit in each fixed degree, using Gaussian moment convergence. The recursive coefficients then agree. The tail estimate is (9) and Markov. Also $4\le\mathbb EH_D^2\le2\pi$ because the leaf coefficient is exactly two.

## 7. Transfer by a contraction and one character at a time

For a linear combination $Y$ of the Gaussian coordinates write $Y[n]$ for its field obtained by replacing each $\gamma_T$ by $Z_T$. Write $\|z\|_{\mathrm{av}}^2=n^{-1}\sum_k |z_k|^2$. The type count, (4) and (5) give, for degree in nodes at most $D$,
$$
 \left|\mathbb E\|Y[n]\|_{\mathrm{av}}^2-\mathbb E Y^2\right|
 \le B_D e_n\mathbb E Y^2,\qquad
 \mathbb E|Y[n](0)|^2\le B_D\mathbb E Y^2 . \tag{11}
$$
Indeed the exceptional characters have fraction at most $\eta$ and the squared absolute coefficient sum is at most $4^D\mathbb E Y^2$.

**Use one cutoff.** For a nonleaf tree $S$ write $U_S=\prod_T h_{m_T}(\gamma_T)$, where $m_T$ is the multiplicity of $T$ among its children. Write $U_S[n]$ for the corresponding product of the $Z_T$ Hermite polynomials. Put
$$
 \mathcal P_D=\mathbb E\phi(H)+\sum_{2\le d_S\le D}\sigma u_S U_S .
$$
By (10), $\mathcal P_D$ is exactly the orthogonal projection of $\phi(H)$ onto the constant and the products indexed by these $S$. In particular
$$
 \mathbb E|\mathcal P_D-\phi(H_D)|^2\le 4\mathbb E|H-H_D|^2
 \le C_r(D\tau^{3/2})^{-r}. \tag{12}
$$
The first inequality follows by the triangle inequality, $|\phi'|\le1$ and the isometry $J$. Each monomial of $U_S$ has weight at most $\sum_T m_Td_T=d_S-1$. The sum of absolute power coefficients of $h_j$ is at most $\exp(Cj\log(2j))$ by the Hermite generating function for $j\ge1$. Multiplying these bounds, then summing at most $4^D$ products with coefficients $|\sigma u_S|\le\sqrt{2\pi}$, bounds the corresponding sum for $\mathcal P_D$ by $B_D$.

Expand the square on the left of (12). The terms are a polynomial of weight at most $2D$, since $\phi(H_D)^2=H_D^2+4\tau$, and a polynomial times one $\phi(H_D)$. The coefficient vector of $H_D$ has norm at most $\sqrt{2\pi}<3$. Apply (7) and the arbitrary-character bound on the exceptional fraction at most $\eta$, obtaining
$$
 \mathbb E\|\mathcal P_D[n]-\phi(H_D[n])\|_{\mathrm{av}}^2
 \le C_r(D\tau^{3/2})^{-r}+\tau^{-1}B_D e_n. \tag{13}
$$

**Contraction.** The Walsh component of $KU_S[n]$ of degree $d_S$ equals exactly $Z_S$. Indeed the product of characters carries the sum of their labels and $K$ multiplies that character by the sign of the sum, or zero if the sum vanishes. Every repeated class loses at least two in sign degree. Every lower term of a Hermite polynomial has fewer child factors. The surviving assignments are precisely those allowed on $S$. Normalization follows from $a_S=\prod m_T!\,a_T^{m_T}$. No factor of two is introduced at self-inverse labels.

By Walsh orthogonality and $\|K\|_{\rm op}\le1$,
$$
 \mathbb E\|KU_S[n]-Z_S\|_{\mathrm{av}}^2
 \le \mathbb E\|U_S[n]\|_{\mathrm{av}}^2-\mathbb E\|Z_S\|_{\mathrm{av}}^2
 \le \tau^{-1} B_D e_n .
$$
For the last inequality apply (7) to $U_S^2$, whose Gaussian expectation is one and whose weight is at most $2D$, and (11) to $Z_S$. The spatial constant is killed by $K$. Cauchy–Schwarz in the at most $4^D$ terms, using $\sum_S\sigma^2u_S^2=\sigma^2$, gives
$$
 \mathbb E\|K \mathcal P_D[n]-(H_D[n]-2Z_\bullet)\|_{\mathrm{av}}^2\le\tau^{-1}B_D e_n . \tag{14}
$$
Combining (13) and (14) with the contraction again proves the same approximation for $K\phi(H_D[n])$ with the additional term $C_r(D\tau^{3/2})^{-r}$.

Choose $v=H_D[n]/\sqrt n$. The zero-coordinate weight changes the vector $\phi(H_D[n])/\sqrt n$ to $\Phi(v)$ by adding $(2+\lambda)e_0$, where $|\lambda|\le 2|v_0|+2\sqrt{\tau/n}$. Since $Z_\bullet=\sqrt n K e_0$, the leaf term cancels. Use (11) to bound $\mathbb E|v_0|^2\le B_D/n$. The sum-of-squares inequality yields
$$
 \mathbb E\|v-K\Phi(v)\|_2^2
 \le C_r(D\tau^{3/2})^{-r}+ C\tau^{-1} B_D e_n . \tag{15}
$$
In particular the exponential factor in the transfer depends only on the total number of nodes. Taking a second, independent degree cutoff for approximating $\phi$ would introduce an unnecessary product of cutoffs.

## 8. Rates, conditioning and expectation

Take $\tau=L^{-\alpha}$. Choose $3\alpha/2<x<1$, possible exactly for the stated range of positive $\alpha$, and put $D=\lfloor L^x\rfloor$. Then $B_D=n^{o(1)}$ since $L^x\log L=o(L)$. In both group regimes $e_n=O(n^{-c})$ for a fixed $c>0$. Equations (11) and (15), with $r$ arbitrarily large but fixed before taking $n$ large, give
$$
 \mathbb E\|v\|_2^2=O(1),\qquad
 \mathbb E|v_0|^2\le n^{-1+o(1)},\qquad
 \mathbb E\|v-K\Phi(v)\|_2^2=O_A(L^{-A})\quad\text{for every }A>0.
$$
On the event of (3), (2) and Cauchy–Schwarz imply $\mathbb E[B\,1_{\text{event}}]=O_A(L^{-A})$ for every $A$. Thus except on probability $O_A(L^{-A})$, we have $B\le\tau^2/16$ and $|v_0|\le\tau/2$. Equation (2) gives $|\log R|\le\tau$. Hence $|R-1|\le2\tau$ for large $n$. Prescribing at most $C\log L$ bits costs a probability factor at most $L^{C\log2}$, absorbed by increasing $A$. This applies to prescribed antipodal presence and to prescribed absence separately.

To pass to moments, the matrix with entries $\epsilon_{i-j}$ plus the identity agrees with the all-ones matrix on the diagonal and on nonedges. Testing it against the feasible SDP matrices yields $\Theta\le1+\|F\epsilon\|_\infty$. Each transformed entry is a real sign sum with squared coefficient sum at most $2n$. Hoeffding and a union bound give $R\le n^{-1/2}+C_b\sqrt L$ except on probability $O_b(n^{-b})$ for any fixed $b$. Always $R\le\sqrt n$. The same estimates with any desired polynomial failure exponent hold conditionally, by starting with a larger $b$. Splitting the expectation of $|R-1|^p$ at these two exceptional events and choosing $A>p(1/2+\alpha)$ and $b>p(1/2+\alpha)$ proves the claimed $L^p$ estimate.

Finally, without conditioning, complementation and the product identity give
$$
 \mathbb E R-1=\tfrac12\mathbb E[(R-1)^2/R]\ge0.
$$
Cauchy–Schwarz, the fourth-moment estimate for $R-1$, and $\mathbb E R^{-2}=\mathbb E R^2=O(1)$ give the asserted $O(L^{-2\alpha})$. The proof does not give a signed leading term for the gap between the two conditional expectations.

## Verification scope

The finite LP intervals use exact rational checks. The analytic bounds above are a mathematical argument, with no numerical optimization premise. They have not been checked in a proof assistant. The exponent $2/3$ marks the parameter restriction of this truncation argument. No optimal-rate assertion is made.
