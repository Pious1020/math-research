# A finite exclusion for Casas–Alvero in degree twelve

**Theorem.** Let $P\in\mathbb C[X]$ have degree exactly 12. Suppose that for each $1\le k\le11$ some complex number, allowed to depend on $k$, is a zero of both $P$ and its ordinary $k$th derivative. Then $P=c(X-r)^{12}$ with $c\ne0$. Conversely each such polynomial satisfies the condition.

This is a computational proof of a previously established result, [Castryck, Laterveer and Ounaïes, Theorem 5](https://arxiv.org/abs/1208.5404). We give the reductions and a fresh verification below. The verification uses exact finite-field polynomial arithmetic in Singular. Its correctness is a dependency of this proof. We make no claim about the priority of any method.

## 1. Initial search and the equations over the integers

The first computation [resultants.py](resultants.py) translates the centroid to zero and makes $P$ monic. Since $P^{(11)}$ vanishes only at the centroid, $P(0)=0$. Thus $P=X^{12}+\sum_{i=1}^{10}c_i X^i$. Define $P^{[k]}$ to be the coefficient of $T^k$ in $P(X+T)$. For every $1\le k\le11$ the equation over $\mathbb Q$ is
$$
 (k!)^{12}\det\operatorname{Syl}(P,P^{[k]})=0.
$$
All 11 matrices are in [system.json](system.json). The computation compared the determinants to ordinary resultants and finite-field gcd tests, with [396 comparisons](resultants.log). The Hasse derivative is the integral normalization used in positive characteristic. When $p\le k$ the ordinary derivative in that characteristic is identically zero and testing it would lose information.

There are nontrivial finite-field examples. [finite.py](finite.py) found 12, 60, 10 and 203 nonpure centered split polynomials over the fields of orders 5, 7, 11 and 13 respectively. The [full coefficient computation](agy-coeff/summary.json) found 100 over the field of order 5 and 4,188 over the field of order 7, allowing gcd roots in extension fields. None of these facts implies existence over $\mathbb C$.

## 2. Normalizations and the triangular recurrence

Suppose a counterexample exists. The coefficient, root and witness relations, with a monic polynomial and an inverse for the difference of two distinct roots, are polynomial equations over $\mathbb Q$. By the weak Nullstellensatz a solution exists over $\overline{\mathbb Q}$. Indeed the ideal over $\overline{\mathbb Q}$ is proper since it has a complex zero. Include all 12 roots with multiplicities by coefficient comparison against their product. We may now work in a number field, separately choosing a valuation over each prime we use. Normalize $v_p(p)=1$, put $v_p(0)=+\infty$, and reduce integral elements modulo the maximal ideal. Residues may lie in extensions of $\mathbb F_p$, and positive valuations may be fractional.

Index a witness by $y_i$ when the derivative order is $12-i$, for $1\le i\le11$. Affine changes of variable and nonzero scaling preserve the common-root conditions. Write
$$
 P(X)=\sum_{i=0}^{12}\binom{12}{i}a_i X^{12-i},\qquad a_0=1.
$$
Dividing the derivative relation by $(12-i)!\binom{12}{i}$ in characteristic zero gives
$$
 a_i=-\sum_{j<i}\binom ij a_j y_i^{i-j}. \tag{1}
$$
Whenever all roots are integral this implies integrality of $a_1,\ldots,a_{11}$. We always translate a root to zero, so $a_{12}=0$. We can always rescale by a nonzero root of minimum valuation, giving integral roots with at least one unit.

At 11, translate the double or higher root $y_{11}$ to zero and rescale as just described. Then $a_{11}=0$. Every intermediate binomial coefficient for $2\le i\le10$ is divisible by 11. Thus $\bar P=X^{11}(X-\bar y_1)$, with $\bar y_1\ne0$ since there is a unit root. Scale by $y_1$ to get
$$y_{11}=0,\quad y_1=1,\quad a_1=-1.$$
The factorization of $\bar P$ shows that precisely one root counted with multiplicity has nonzero residue, and that root is exactly 1. In particular it is simple. Other witnesses are either 0 or have strictly positive 11-adic valuation.

Let $S=\{i\in[2,10]:y_i=1\}$ and let $A_i$ be obtained from (1) by replacing each witness different from 1 by 0. We have $a_i\equiv A_i$ modulo the maximal ideal. From $P(1)=0$ we get
$$
 -1+\sum_{i=2}^{10}\bigl(\binom{12}{i}/11\bigr)a_i=0.
$$
Substitution of $A_i$ into the left hand side gives an integer divisible by 11. This leaves 48 of the 512 subsets, as checked by the function `profiles` in [verify.py](proof/verify.py).

## 3. Equality patterns and the other two small primes

Keep the witness equalities, but renormalize separately for each of $(p,j)=(2,8),(3,9)$. Translate $y_j$ to zero and scale to integral roots with a unit. We have $a_j=0$. The only intermediate binomial coefficients not divisible by $p$ have indices $j,12-j$. Thus $a_{12-j}$ is a unit. Since $12-j$ is a power of $p$, (1) gives $a_{12-j}\equiv-y_{12-j}^{12-j}$. Consequently $y_{12-j}$ is a unit, and we may rescale it to 1. In both cases $\binom{12}{12-j}\equiv1\pmod p$, so
$$\bar P=X^j(X-1)^{12-j}.$$
In particular $y_4\ne y_8$ and $y_3\ne y_9$. Every witness reduces to 0 or 1. The two residue classes have capacities $j$ and $12-j$ counted with multiplicity.

A stronger constraint follows before reduction. Eliminate $a_{12-j}$ by (1) at 1 and put $a_j=0$ in $P(1)$. The resulting coefficients $b_i$ for $0\le i\le11$ are obtained by starting with $\binom{12}{i}$, subtracting $\binom{12}{12-j}\binom{12-j}{i}$ when $i<12-j$, and setting the entries $j,12-j$ to zero. Each $b_i$ is divisible by $p$. Hence the residues must satisfy
$$\sum_{i=0}^{11}(b_i/p)\bar a_i=0.$$
The recurrence on binary witnesses gives 128 admissible bit patterns for 2 and 96 for 3. For each prime equal witnesses must have equal bits. Distinct labels must fit the two capacities, counting label 0 with at least $12-\max\{i\le10:y_i\ne0\}$ copies. This multiplicity follows from (1) in the original normalization at 11. The label is tied to the multiple root throughout all subsequent affine changes.

Enumerate equality patterns by reserving labels 0 and 1 in the 11-adic normalization. Read $y_2,\ldots,y_{10}$ in order. When $i\in S$, use 1. Otherwise use 0, a previously created free label, or the next unused label starting at 2. This gives every partition uniquely, including possible repetitions. Discard incompatible residue patterns as above. Nine subsets remain,
$$
 (3,8), (5,6), (6,8), (6,9), (7,9),
 (3,4,5), (5,6,7), (5,6,9), (5,6,7,9).
$$
The counts by number $r=1,\ldots,7$ of distinct free labels are $16,308,1027,977,341,46,2$, a total of **2,717**. There are no cases with $r=0$, and every survivor has $y_{10}\ne0$. The program checks these counts.

## 4. Divided differences and the first valuation scale

For a fixed pattern write $z_2,\ldots,z_{r+1}$ for the free labels. Formula (1) gives integer polynomials $a_i(z)$. Set $F=P/X^2$. Start with $F(1)$ as the first equation. Successively divide $F$ by $X-z_2$, then the quotient by $X-z_3$, and so on, retaining all $r$ remainders as equations. Do not divide by $X-1$ in this step. The divisibility holds because the free labels are distinct nonzero roots in characteristic zero. Reducing the successive monic divisions preserves multiplicity when two residues happen to coincide. Directly evaluating the polynomial at the reduced labels would generally be weaker.

Put $m=\max S$. We first treat the 2,661 patterns with $11\nmid A_m$. The other 56 go directly to §7. Let $\lambda$ be the smallest positive valuation among the nonzero roots other than 1. For $i>m$ through 10, induction in (1) gives $v_{11}(a_i)\ge(i-m)\lambda$. If $0<\lambda<1/(m-1)$, at a root of valuation $\lambda$ the term $-12X^{11}$ has valuation $11\lambda$. The monic term has larger valuation. Every term indexed $2\le i\le m$ has valuation at least $1+(12-m)\lambda>11\lambda$. The same lower bound holds for $m<i\le10$ by the induction. A unique least term cannot sum to zero. Hence $\lambda\ge1/(m-1)$.

For any tested rational scale $s=a/b>0$ in lowest terms, take $t^b=11$ in an algebraic extension and substitute $z=t^a Z$. For each equation $f=\sum c_e z^e$, write $c_e=11^{v_e}u_e$ with $11\nmid u_e$, omitting zero coefficients. Divide the substituted equation by $t^L$, $L=\min_e(bv_e+a|e|)$. Reduction gives
$$
 f_0(Z)=\sum_{bv_e+a|e|=L}\bar u_e Z^e. \tag{2}
$$
An identically zero equation is left zero. This division is exact term by term. It is valid whenever the variables $Z$ are integral. If $s$ equals the minimum valuation among the labels, at least one $\bar Z$ is nonzero.

At $s=1/(m-1)$ the reduced ideal contains 1 for **1,938** patterns. In more cases we prove that particular coordinates vanish. In a quotient of finite vector-space dimension $h$, reducing repeated squares of a coordinate to zero certifies that it vanishes at every geometric point. The bound tested is a power of two at least $h$. Only an explicit reduction to zero is accepted.

## 5. A second rescaling

Suppose all free labels occurring at indices $m+1,\ldots,10$ reduce to zero in §4. At least one of these labels is nonzero in characteristic zero because $y_{10}\ne0$ and $m<10$. Let $u$ be one of minimum valuation $\rho$ among those nonzero later labels. Then $\rho>1/(m-1)$. Set $d=12-m$, $Y_l=y_{m+l}/u$ for $1\le l\le d-2$, and $Y_{d-1}=0$. These are integral and at least one is a unit.

For $0\le l\le d-2$ the elements $a_{m+l}/u^l$ are integral by (1) with $\rho$ in place of $\lambda$. Since $m+l\le10$, all $\binom{m+l}m$ are 11-adic units. Define
$$
 B_l=\overline{\frac{a_{m+l}}{a_m\binom{m+l}m u^l}}.
$$
Then $B_0=1$. In (1) the terms $j<m$ vanish after division and reduction, and $\binom{m+l}{m+k}\binom{m+k}m=\binom{m+l}m\binom lk$. Therefore $B_l=-\sum_{k<l}\binom lk B_k\bar Y_l^{l-k}$.

The polynomial $P(uT)/(\binom{12}m a_m u^d)$ is integral. For $i=0,1$ this uses $(m-1)\rho>1$ and $v_{11}(\binom{12}m)=1$. For $2\le i<m$ the extra factor $u^{m-i}$ suffices. The surviving coefficients use $\binom{12}{m+l}\binom{m+l}m=\binom{12}m\binom dl$. Hence the reduction is
$$
 R(T)=\sum_{l=0}^{d-2}\binom dl B_l T^{d-l}.
$$
The polynomial $R(T)/T^2$ must be divisible by the product of $T-\bar Y_l$ taken once per **distinct nonzero characteristic-zero label** among the later witnesses. Indeed this division was exact before reduction, and monic division preserves integrality. Even a label reducing to zero contributes a factor. These are homogeneous equations on the later labels. If their ideal is zero-dimensional, its only possible geometric point is the origin, since a nonzero point would give an entire line. This contradicts the unit label.

There are 83 distinct later-label patterns to check. Using only cases with a zero-dimensional homogeneous ideal, and explicit vanishing of the later coordinates at the first scale, excludes **619** more original patterns.

## 6. Lifting obstructions for the three remaining large systems

Encode a pattern by the nine labels of $y_2,\ldots,y_{10}$ in that order. Among the remaining 160 cases, three have at least five free labels. All three have $S=(3,4,5)$.

**Linear obstruction.** Suppose an integral system of $r+1$ equations in $r$ variables is written as $G(Z,t)$ with integral polynomial coefficients, $v_{11}(t)=1/b$ and $b>1$. If $Z$ solves it, then at $(\bar Z,0)$ the square matrix
$$
 \big[\partial_Z \bar G\mid \partial_t\bar G\big] \tag{3}
$$
is singular. To see this, take any integral lift $Z_0$ of $\bar Z$ in an unramified extension of $\mathbb Q_{11}$ and work in a common finite extension containing the proposed solution. Such a lift exists because all the finitely many residues lie in a finite field and that field lifts to an unramified extension. Equivalently one can lift an irreducible polynomial generating the finite residue field to a monic polynomial over $\mathbb Z_{11}$ and use a root with the chosen reduction. Then $G(Z_0,0)$ has valuation at least 1 coordinatewise, since the value group of the unramified extension is $\mathbb Z$. Let $\eta$ be the least valuation among the entries of $(Z-Z_0,t)$. We have $0<\eta\le1/b$. Taylor terms of order at least two have valuation at least $2\eta$. Divide the equations by a coordinate of valuation $\eta$ and reduce. This gives a nonzero kernel vector for (3).

For **211134567** put $t^4=11$ and $z=t Z$. Use the normalized integral polynomials underlying (2), keeping the terms of $t$-degree 0 and 1 for the two blocks of (3). Their degree-zero equations define a quotient of dimension 8 over $\mathbb F_{11}$. Adjoining the determinant of (3) gives the unit ideal. The function `augmented_job` computes that determinant by Laplace expansion with reduction modulo the initial ideal. This excludes even solutions whose coordinates have further ramification.

For **211130456** and **211133456** take $s=\min_l v_{11}(z_l)$ over the free labels. We know $s\ge1/4$. The only breakpoints of the minima $\min_e(v_e+s|e|)$ for the equations on this half-line are $1/4$ and $1$. The function `breaks` checks every pair of distinct degrees for an intersection at which both attain the minimum. On each complementary open interval, precisely the same terms have minimum weight. The initial forms (2) thus remain unchanged. Tests at $1/4,5/8,2$ force every coordinate to vanish or the ideal to be the unit ideal. These cover the point $1/4$, the interval $(1/4,1)$ and the interval $(1,\infty)$.

At $s=1$ both residual systems have the single point
$$x=(6,0,9,6,1)\in\mathbb F_{11}^5.$$
The verifier reduces each coordinate minus its stated value to zero. For each equation take $G_i(Z)=11^{-L_i}f_i(11Z)$ with the minimum exponent from (2). In both cases $[DG(x)\mid G(x)/11]$ reduces to
$$
\begin{pmatrix}
4&7&0&0&0&9\\
0&6&4&8&4&4\\
0&6&8&10&0&10\\
0&1&0&0&0&9\\
6&5&3&6&0&9\\
10&6&10&10&10&9
\end{pmatrix}
$$
of determinant $5\pmod {11}$. Here $x$ is lifted by its displayed integer coordinates. In computing this matrix, `integral_jacobian` omits terms of rescaled degree at least two in $t=11$. Such terms carry a factor $11^2$, so both their derivatives with respect to $Z$ and their values divided by $11$ reduce to zero modulo $11$. Changing the lift by $11h$ adds $DG(x)h$ to the final column on reduction, leaving the determinant unchanged. For a solution with this reduction, divide the expansion $0=G(x)+DG(x)(Z-x)+O((Z-x)^2)$ by a coordinate of minimum valuation among $(Z-x,11)$. The quadratic remainder vanishes on reduction, giving a nonzero kernel vector for this invertible matrix. Hence both cases are impossible.

## 7. Projective tests in at most four variables

The remaining **157** patterns comprise 6, 43, 72 and 36 cases in respectively one, two, three and four free labels. Form the same successive remainders as in §4, this time starting the divisions at 1 and **retaining the quotient** after this first division. This is valid since the free labels all differ from 1. Homogenize each equation to its actual total degree over the integers using a new coordinate $z_0$. A characteristic-zero solution gives a projective solution at $z_0=1$.

Use the prime $q=32003$, checked by trial division. At a place over $q$ scale a hypothetical solution, including $z_0$, by the inverse of a coordinate of least valuation. All coordinates are then integral and one is a unit, so reduction gives a nonzero projective solution over an algebraic extension of $\mathbb F_q$. Both possible patches are checked.

* If $z_0\ne0$ in the residue field, normalize it to 1. The affine equations have Gröbner basis containing 1 in every case.
* If $z_0=0$, the top homogeneous parts over the integers, reduced modulo $q$, must have a nonzero common zero. Their quotient is finite-dimensional in every case, which rules this out by homogeneity.

The [independent calculation](agy-review/REPORT.md) repeated the two-patch tests at 31991 with the witness order reversed. All 157 passed. There is no inference from failure to find a rational point over a prime field. The ideal tests exclude points over its algebraic closure.

This accounts for all $1938+619+3+157=2717$ cases. The assumed counterexample is impossible. The converse follows by differentiating the proposed pure power.

## Replay and formal scope

Run [the standalone verifier](proof/verify.py) with Python 3.10 or later and Singular 4.4.1, using the executable name on PATH or the environment variable `SINGULAR`. It needs no Python libraries outside the standard library. It regenerates the list and all Gröbner-basis inputs from scratch. The choice of worker count affects runtime only.

```sh
cd proof
python3 verify.py --workers 4 --output replay.json
cmp replay.json checked.json
```

The [recorded run](proof/checked.json) gives all exclusions and intermediate dimensions. A zero quotient dimension means the unit ideal. A positive finite quotient dimension is used only with homogeneity, explicit reductions, or the additional lifting tests. Positive-dimensional ideals give no exclusion by themselves. The full computation relies on arithmetic, the polynomial algorithms and the valuation arguments above.

[CasasTaylor.lean](../lean/CasasTaylor.lean) states the original degree-twelve proposition with separate roots for each derivative. It proves the common-witness case in arbitrary degree, and the case of at most two distinct roots with the original separate witnesses, including the Taylor and nonvanishing lemmas. The 2,717-case computation is outside Lean.
