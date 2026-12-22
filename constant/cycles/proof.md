# How often does repeated squaring preserve the number of distinct cycle lengths?

Let $\sigma$ be a uniformly random permutation of $n$ points. Write $D(\sigma)$ for the number of **different lengths** among the cycles in its disjoint cycle decomposition. Fixed points count as one length if there are any. Put
$$ p_n=\Pr\{D(\sigma)=D(\sigma^2)=D(\sigma^4)=D(\sigma^8)=\cdots\} . $$

**The constant.** The limiting probability exists. To 120 places, truncated,
~~~
C = 0.411263192282855374803623661881644871463490329238524568816954416774113033381791526165038459869671387184364356264089584982...
~~~
[Integer proof of the digits](integer_check.log) · [Independent interval evaluation](certify.log) · [Checks on finite permutations](finite.log)

A formula involving only the odd integers and exponentials is
$$
 \boxed{\displaystyle C=\prod_{\substack{m\ge1\\m\ {\rm odd}}}
 e^{-2/m}\left(1+\sum_{j\ge0}\left(\exp(1/(2^jm))-1\right)\right).} \tag{1}
$$

There are two other ways the same number appears. The convergence obeys
$$ p_n=C+C\,\frac{\log_2 n}{n}+O(1/n). \tag{2} $$
If $X_n$ is the eventual decrease in $D$ under repeated squaring and $X$ is its limiting random variable, then
$$ d_{\rm TV}(X_n,X)= C\,\frac{\log_2 n}{n}+O(1/n). \tag{3} $$
Here $d_{\rm TV}$ denotes half the sum of absolute differences of the probability masses. The remainder in (2) has genuine oscillations. In fact, writing $\Delta_n=n(p_n-p_{n-1})$,
$$ \lim_{k\to\infty}\Delta_{2^k+1}=-1,\qquad
   \lim_{k\to\infty}\Delta_{2^k+3}=5/6. \tag{4} $$
In particular these probabilities increase infinitely often and decrease infinitely often. No constant $b$ can improve (2) to $p_n=C+(C\log_2 n+b)/n+o(1/n)$.

These are proposed mathematical results with proofs below. The [recognition check](recognize.log) found no OEIS matches for the 16-digit prefix or for the finite counting sequence, and recovered two control entries. That is evidence for treating (1) as a candidate for a new constant. It does not establish historical priority, irrationality or transcendence.

## 1. Cycle lengths under powers

A cycle of length $l$ turns into $\gcd(l,b)$ cycles of length $l/\gcd(l,b)$ when the permutation is raised to a positive integer power $b\ge2$. Thus the number of distinct lengths never increases. For $b=2$, length $2^jm$ with $m$ odd eventually gives only length $m$. For instance, lengths $3,3,12$ initially contribute two distinct lengths. After two squarings both contribute the single length 3. Repeated lengths in the original permutation are permitted.

We prove a more general version of (2). Fix $b\ge2$. Let $S$ be the nonempty set of primes dividing $b$, $r=|S|$, $A$ the set of positive integers with prime factors only in $S$ (including 1), and $M$ the positive integers coprime to $b$. Put
$$ Z=\sum_{a\in A}a^{-1}=\prod_{p\in S}(1-1/p)^{-1},\qquad
 T_n=\frac{(\log n)^r}{n\,r!\prod_{p\in S}\log p}.$$
Every length has a unique representation $ma$ with $m\in M$ and $a\in A$. Its eventual length under repeated powering is $m$. Accordingly, if $s_m$ counts the different multipliers $a$ present in family $m$, the loss is $X_n=\sum_m(s_m-1)_+$. We keep the same notation for general $b$ in §§1–2.

For $l=ma$ let $x_l=z^l/l$. Use an auxiliary variable $u$ to record the loss. For each $m$ let
$$
 h_m(z,u)=\exp\left(-\sum_{a\in A}x_{ma}\right)
 \sum_{\substack{I\subset A\\I\ {\rm finite}}}u^{(|I|-1)_+}
                 \prod_{a\in I}(\exp(x_{ma})-1).
$$
Write $H(z,u)=\prod_{m\in M}h_m(z,u)$. Then exactly
$$ \sum_{n\ge0} z^n \mathbb E[u^{X_n}]=\frac{H(z,u)}{1-z}. \tag{5} $$
Indeed a permutation with $k_l$ cycles of length $l$ has probability weight $1/\prod_l l^{k_l} k_l!$ when summed over all permutations with these multiplicities. The nonempty sets of cycles at a selected length supply $\exp(x_l)-1$, and the exponential factors in $H$ multiply to $1-z$.

For a polynomial or series in $u$ use the norm $\|g\|=\sum_i |[u^i]g|$. For a power series in $z$ with coefficients of this kind, the total mass means the sum of their norms. These norms are submultiplicative. Put $g_m=h_m-1$. Before substituting for the $x_l$, all monomials of $g_m$ have degree at least two. Its quadratic part is
$$ (u-1)\sum_{a<c,\ a,c\in A}x_{ma}x_{mc}. \tag{6} $$
The absolute coefficients, with the $u$ norm, are majorized by $\exp(2\sum_a x_{ma})$ in degrees two and higher, by multiplying the nonnegative series and forgetting the signs and powers of $u$. In particular the total mass $w_m$ of $g_m$ is $O_b(m^{-2})$. Hence $H$ has finite total mass, and (5) converges coefficientwise in the $u$ norm to $H(1,u)$ in the sense that $\mathbb E[u^{X_n}]\to H(1,u)$.

There is a direct probabilistic description of the limit. Independently at each length $l$ take a Poisson count of mean $1/l$. Within each family count the occupied lengths and subtract one if nonempty. The sum of these losses is $X$, finite almost surely since the expected number of occupied pairs is at most $\sum_m Z^2/(2m^2)<\infty$. Each family's generating function is $h_m(1,u)$. Thus $H(1,0)=\Pr(X=0)$ is a positive product, since its factors are positive and their deviations from one are summable. For $b=2$ this gives (1).

## 2. A sharp estimate for the whole law

We prove in the $u$ norm that
$$ \mathbb E[u^{X_n}]=H(1,u)+(1-u)H(1,u)T_n+
 O_b\!\left(\frac{(1+\log n)^{r-1}}{n}\right). \tag{7} $$
Define $L(y)=1+\log y$ for $y\ge1$. We give details to control concentration near individual lengths, which matters for (4).

**Counting multipliers.** The exponent vectors with $a\le y$ are lattice points in the simplex $\sum_{p\in S}e_p\log p\le\log y$, $e_p\ge0$. The unit cubes based at these points cover that simplex and lie in the simplex enlarged by $\sum_p\log p$ on the right. Comparing volumes gives
$$ \#\{a\in A:a\le y\}=\frac{(\log y)^r}{r!\prod_{p\in S}\log p}+O_b(L(y)^{r-1}). $$
In particular any dyadic interval $[y,2y]$ contains $O_b(L(y)^{r-1})$ multipliers. Dyadic summation gives
$$
 \sum_{a>y,\ a\in A}a^{-1}=O_b(L(y)^{r-1}/y),\qquad
 \sum_{a\le y,\ a\in A}a=O_b(yL(y)^{r-1}). \tag{8}
$$
Counting the allowed residues modulo $b$ and summing by parts gives $\sum_{m>y,\ m\in M}m^{-2}=1/(Zy)+O_b(y^{-2})$.

**The quadratic tail.** Summing the scalar tail of the pair sum in (6) over $m$ gives
$$
 Q(n)=\sum_{\substack{a,c\in A\\ a<c}}\frac{1}{ac}
     \sum_{\substack{m\in M\\m> n/(a+c)}}\frac{1}{m^2}
 = T_n+O_b(L(n)^{r-1}/n). \tag{9}
$$
Indeed $a+c>n$ implies $c>n/2$, giving the allowed error by (8). For the remaining pairs the error in the inner sum contributes at most $O_b(n^{-2}\sum_{c\le n}c\sum_{a<c}1/a)$, again sufficient. Its main term is
$$ \frac1{Zn}\sum_{\substack{a<c\\a+c\le n}}(1/a+1/c),\qquad a,c\in A.$$
We can sum instead over $a<c\le n$, at a cost $O_b(L(n)^{r-1}/n)$ since only the top dyadic interval changes and each inner sum is at most $2Z$. For each $c$ the $1/a$ sum differs from $Z$ by $O_b(L(c)^{r-1}/c)$, including $a=c$ in the error. The $1/c$ sum is $O_b(L(c)^r/c)$. These errors are summable over the multipliers $c$ by dyadic counting. This proves (9).

**Higher degrees and products.** Write $\mathcal T_y g=\sum_{k>y}[z^k]g$ and use $\mathcal A_y g=\sum_{k>y}\|[z^k]g\|$ for the absolute tail. For the degree-$j$ majorant of $g_m$, if its total $z$-degree exceeds $y$ then at least one multiplier is larger than $y/(mj)$. Its mass is bounded by
$$ \frac{2^j j Z^{j-1}}{j!m^j}
           \sum_{\substack{a\in A\\a>y/(mj)}}\frac1a .$$
For $y\ge1$ the last sum is at most $O_b(mjL(y)^{r-1}/y)$, also when the argument is below one. Thus the sum of all tails of degrees $j\ge3$ over $m$ is $O_b(L(y)^{r-1}/y)$, by summing $m^{1-j}$ and the factorial series. This also bounds $\sum_m w_m\mathcal A_y g_m$ using the same estimate for $j=2$ and $w_m=O_b(m^{-2})$. Combining with (9) gives
$$
 \sum_m\mathcal T_n g_m=(u-1)T_n+O_b(L(n)^{r-1}/n),\qquad
 A(y):=\sum_m\mathcal A_y g_m=O_b(L(y)^r/y).
$$
Moreover the summed absolute mass in $(n-\sqrt n,n]$ is $O_b(L(n)^{r-1}/n)$ by subtracting the two quadratic tails in (9) and using the higher-degree estimate. The variation of $T_y$ across that interval is $O_b(L(n)^r/n^{3/2})$.

We justify replacing the tail of the entire product by the sum of its individual tails. Expand in subsets of factors $g_m$. A term with at least two individual degrees above $n$ is overcounted by at most its number of such pairs, costing at most $e^W A(n)^2$, where $W=\sum w_m$. Terms whose largest degree is in $(n-\sqrt n,n]$ cost at most $e^W$ times the preceding interval bound. For the remaining terms with total degree above $n$ and $j\ge2$ selected factors, one degree exceeds $n/j$ and a different degree exceeds $\sqrt n/j$. The summed bound is
$$
 \sum_{j\ge2}\frac{W^{j-2}}{(j-2)!} A(n/j) A(\sqrt n/j)
   =O_b(L(n)^{2r}/n^{3/2}).
$$
For arguments below one use $A(y)\le W$. In this bound the first two factors are distinguished, and the factorial counts the others without order. Consequently, up to $O_b(L(n)^{r-1}/n)$,
$$ \mathcal T_n H=\sum_m(\mathcal T_n g_m)\prod_{\ell\ne m}h_\ell(1,u)
    =H(1,u)\sum_m\mathcal T_n g_m .$$
In the second equality the additional error is bounded by $e^W\sum_m w_m\mathcal A_n g_m$. Finally (5) subtracts this tail from $H(1,u)$, proving (7). Setting $u=0$ and $b=2$ proves (2).

## 3. Why the same constant controls total variation

Take $b=2$. Write $p_j^*=\Pr(X=j)$. We show these masses are strictly decreasing. For one odd part $m$, put $w_i=\exp(1/(2^im))-1$, $i\ge0$, and let $e_j$ be their elementary symmetric sums. The masses of that family's loss, up to their common factor $e^{-2/m}$, are $g_0=1+e_1$ and $g_j=e_{j+1}$ for $j\ge1$. In this section $g_j$ denotes a number.

First, $w_{i+1}\le w_i/2$. Separating products that use the first index and shifting all others one place gives
$$ e_{j+1}\le w_0\,2^{-j} e_j+2^{-j-1}e_{j+1},\qquad
 e_{j+1}/e_j\le 2w_0/(2^{j+1}-1). $$
Since $e-1<7/4$ for Euler's number $e$, this implies $(j+1)g_{j+1}\le j g_j$ for every $j\ge1$.

Second, we claim $\rho=\sum_{m\ {\rm odd}}g_1/g_0<1$, with the masses in each term taken from that family. For $x_i=1/(2^im)$, convexity on $[0,x_i]$ gives $w_i\le x_i(1+w_i/2)$. Since $w_i<2$, $(1+w_i/2)(1+w_j/2)\le1+w_i+w_j$ for $i\ne j$. Thus
$$ e_2/(1+e_1)\le \sum_{i<j} x_i x_j=4/(3m^2). $$
For $m\ge3$ odd the sum is at most $\pi^2/6-4/3<1/3$. For $m=1$,
$$ e_1=\sum_{j\ge1}\frac{1}{(1-2^{-j})j!}\in(2.90,2.92). $$
The first four terms suffice for the lower bound. Bound the remaining tail by $(32/31)(6/5)/5!$ for the upper one. The first three $w_i$ exceed $1.70,0.64,0.28$ by the exponential series. Hence
$$ g_1/g_0\le\frac{2.92^2-1.70^2-0.64^2-0.28^2}{2(1+2.90)}<2/3. $$
This proves the claim.

Apply these inequalities to a finite product of the normalized family generating functions, whose coefficients we denote by $P_j$. Differentiating the product, the terms from family loss 1 contribute at most $\rho P_j$ to $(j+1)P_{j+1}$. For a family loss $i+1\ge2$ use $(i+1)g_{i+1}\le i g_i$. Summing these bounds counts each configuration of total loss $j$ with weight $j$. Thus $(j+1)P_{j+1}\le(\rho+j)P_j$. This passes to the limit, and all the limiting masses are positive, already by allowing just family 1 to have nonzero loss. The sum of absolute coefficients of $(1-u)H(1,u)$ is therefore $2p_0^*=2C$. Equation (3) follows from (7).

## 4. Oscillations on dyadic subsequences

Again use $b=2$ and put $u=0$. Temporarily write $h_m(z)=h_m(z,0)$ and $H(z)=H(z,0)$. Define
$$
 E_m(z)=\exp\left(-\sum_{j\ge0}x_{m2^j}\right),\qquad
 B_m(z)=\prod_{\ell\ {\rm odd},\ \ell\ne m}h_\ell(z).
$$
For every fixed odd $m\ge1$ and fixed integer $c\ge1$ we have
$$
 \lim_{k\to\infty}\Delta_{m2^k+c}=[z^c](E_m-h_m) B_m. \tag{10}
$$
These rational values together with zero give all subsequential limits of $\Delta_n$.

Indeed, by (5) $\Delta_n=[z^n]zH'(z)$. Differentiating one length $l=m2^j$ gives
$$ z H'(z)=\sum_{m\ {\rm odd},\,j\ge0} z^{m2^j} D_{m,j}(z) B_m(z),\quad
 D_{m,j}=E_m\exp(x_{m2^j})-h_m .$$
Here $D_{m,j}$ has zero constant term, is supported in multiples of $m$, and for $q\ge1$ satisfies
$$ |[z^q] D_{m,j}|\le 4e^4/q. $$
To see this, both summands are majorized by $V_m=\exp(2\sum_i x_{m2^i})$. The coefficients of $zV'_m=2\sum_i z^{m2^i}V_m$ are bounded by $2V_m(1)\le2e^4$.

All $B_m$ are coefficientwise dominated in absolute value by the summable series $B^*=\prod_{\ell}(1+|h_\ell-1|)$, where bars here mean taking absolute values of coefficients and $\ell$ runs over odd indices. Fix an index $a$ from $B_m$ and put $N=n-a$. By the support condition the contribution for that index is bounded by $4e^4[z^a]B^*$ times
$$
 \sum_{\substack{m\mid N,\ m\ {\rm odd}\\m2^j<N}}\frac1{N-m2^j}. \tag{11}
$$
For $N\le1$ the sum is empty. Terms with $N-m2^j\ge N^{1/3}$ have sum $o(1)$ as $N\to\infty$, since there are at most $(1+\log_2 N)\tau(N)$ of them and $\tau(N)=O(N^{1/6})$. The last elementary bound follows by absorbing the finitely many primes $p<64$ into a constant and using $a+1\le 2^a\le p^{a/6}$ at all larger primes. For smaller positive remainders we have $m\mid N-m2^j$, so $m<N^{1/3}$ and $2^j>N^{2/3}/2$ for large $N$. There can be at most one such length. Any two would be distinct multiples of the smaller power of two in an interval shorter than it. Thus (11) is uniformly bounded.

For fixed $a$, a contribution bounded away from zero along any subsequence requires a bounded positive remainder $q=N-m2^j$ on a further subsequence. Then $m\mid q$, so both $m,q$ may be fixed on that subsequence. In particular $n=m2^j+c$, with $c=q+a$ fixed. Distinct odd parts and offsets give subsequences meeting only finitely often, since the difference of the two offsets is divisible by arbitrarily high powers of two at any infinite intersection. For a prescribed subsequence in (10), the sole possible surviving length is therefore $m2^k$ itself. For fixed $q=c-a$ the factor $\exp(x_{m2^k})$ does not affect the coefficient of degree $q$ for large $k$. Dominated convergence over $a$ proves (10). The same bounds show that a nonzero limit requires such a subsequence, by first truncating the summable majorant over $a$. Zero occurs along $n=2^k$, where no fixed positive offset is possible.

For $m=1$, $B_1=1+O(z^9)$, $h_1=1-z^3/2+O(z^4)$ and $E_1=\exp(-z-z^2/2+O(z^4))=1-z+z^3/3+O(z^4)$. This gives (4). Each coefficient on the right of (10) uses only finitely many rational operations.

## 5. Computing and certifying the constant

Put $f(x)=1+\sum_{k\ge1}Z_k x^k/k!$ with $Z_k=\prod_{p\in S}(1-p^{-k})^{-1}$. The zero-loss probability is $\prod_{m\in M} e^{-Z/m}f(1/m)$. Write $c_k=[x^k]\log f(x)$, so $c_1=Z$. For $A_0>4Z$, the log of the product over $m>A_0$ is
$$
 \sum_{k\ge2} c_k\left(\frac{\zeta(k)}{Z_k}
                  -\sum_{\substack{m\le A_0\\m\in M}}m^{-k}\right).
$$
At $|x|\le1/(4Z)$ the absolute series for $f-1$ is at most $Z(e^{1/(4Z)}-1)\le 1/3$, since $Z\ge1$ and $e^y\le1/(1-y)$ for $0\le y<1$. The logarithm series gives $|c_k|\le(4Z)^k$. Truncating at $K$ thus costs at most
$$
 \frac{4Z}{K(1-4Z/(A_0+1))}\left(\frac{4Z}{A_0}\right)^K.
$$
For individual factors at $0\le x\le1$ truncating $f$ at degree $K$ costs at most $2Z/(K+1)!$.

[certify.py](certify.py) uses ball arithmetic with $A_0=80,K=150$, computes log coefficients by differentiating $\log f$, and evaluates the zeta values with python-flint. The more elementary [integer_check.py](integer_check.py) uses only integers. Here are its independent choices for $b=2$.

* Work with endpoints in units $1/D$ for $D=2^{821}$, rounding out at every step. Use $A_0=64$ and $K=120$. Multiply the small factors $f(1/m)$ directly. Instead of a log recurrence take the alternating powers of $f(y/4)-1$ through degree 120. At $y=1$ this last series has sum at most $2(e^{1/4}-1)<2/3$, so the absolute log series there is at most $\log3<2$. Thus the truncation bound above applies with $4Z$ replaced by 4 and an extra factor 2.
* Compute the alternating zeta sum $\eta(k)=(1-2^{1-k})\zeta(k)$ by the first $J+1=821$ rows of Euler's transform. Its $j$th row is $2^{-j-1}\sum_{i=0}^j(-1)^i\binom ji(i+1)^{-k}$. Each inner sum is in $[0,1]$ by integrating $(1-x)^j$ against $(-\log x)^{k-1}dx/(k-1)!$ on $[0,1]$. Summing the geometric series inside that integral proves the transform and bounds the discarded tail by $1/D$. After multiplying by $D$, the coefficient of $(-1)^i(i+1)^{-k}$ is $\sum_{j=i}^J 2^{J-j}\binom ji=\sum_{j=i+1}^{J+1}\binom{J+1}j$ by Pascal's identity. Rounding the $J+1$ signed summands down and allowing the tail gives a total error at most $J+2$ integer units.
* Finally divide the product of the small factors by the exponential of $2\sum_{m\le64,\ m\ {\rm odd}}1/m$ minus the log tail. The exponent is checked to be in $[0,10]$, so keep terms through order 300 and bound the remaining positive series by $2\cdot10^{301}/301!$. Both endpoints lie strictly between the same consecutive multiples of $10^{-120}$ as in the ball calculation.

[finite.py](finite.py) independently counts favorable permutations using labelled disjoint cycles and checks every permutation through order eight by actually squaring it. It gives the initial counts
$$ 1,1,2,3,18,65,360,3549,25270,164961,1705410,\ldots $$
starting at order zero. For reproduction, run the following in this directory.

~~~sh
python3 integer_check.py
python3 finite.py
python3 certify.py
python3 recognize.py --oeis
~~~

The first two checks need only Python. The last two use python-flint and mpmath, respectively, and the optional OEIS check needs internet access. The 16-digit and finite-sequence lookups found no entry in the recorded run. The positive controls were [the Kac constant](https://oeis.org/A093601) and [the Fibonacci numbers](https://oeis.org/A000045). The finite integer-relation searches use coefficient bound $10^6$ and the explicit bases in [recognize.py](recognize.py).
