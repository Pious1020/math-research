# Two constants from the real critical points of a random polynomial

Let $P_n(x)=\sum_{j=0}^n \xi_j x^j$ with independent real standard normal $\xi_j$.
Let $E_{n,d}$ be the expected number of distinct real zeros of its $d$th derivative, with $n>d\ge0$. All logarithms are natural.

**Result for critical points.** With $N=n+1/2$,
$$
 E_{n,1}=\frac{1+\sqrt3}{\pi}\log N + K
  +\frac{L-(\log N)/(4\pi)}{N^2}
  + O\left(\frac{\log N}{N^4}\right).
 \tag{1}
$$
Thus the two numbers are intrinsic limits. $K$ is the limiting excess over the leading term. To obtain $L$, subtract that term and $K$, multiply by $N^2$ and add $(\log N)/(4\pi)$. The [interval calculation](certify.log) gives the following decimal prefixes, truncated toward zero.

~~~
 K = 0.2967285625927851473345253288441056927467237473067735221289960072962558351014045632921416155950808191...
 L = -0.2784825463588523071635044004041627273733324487106878264396655344640135339169459112084035170803250367...
~~~

**More generally**, fix $d$ and put $N=n+1-d/2$. For each integer $m\ge0$ there are real $B_{d,j}$ and rational $A_{d,j}$ for $j\ge1$ such that
$$
 \pi E_{n,d}=(1+\sqrt{2d+1})\log N+B_{d,0}
 +\sum_{j=1}^{m}\frac{A_{d,j}\log N+B_{d,j}}{N^{2j}}
 +O_{d,m}(N^{-2m-2}\log N),\qquad A_{d,1}=-d/4.
 \tag{2}
$$
In particular the next logarithmic term in (1) is $-13\log N/(64\pi N^4)$. The proof below constructs the coefficients. It explains the choice of offset in $N$ and why odd powers vanish.

[Do, Nguyen and Vu, p. 6](https://arxiv.org/pdf/1507.04994#page=6) give the leading term with an $O(1)$ remainder under broader hypotheses. Here the Gaussian law is essential to the calculation. These are proposed results with a written proof and numerical checks. A literature search can miss an earlier evaluation or a different representation of the same numbers.

## 1. Exact integral and the two scales

Write $D=2d+1$, $h=1/N$, $k=j-(d-1)/2$ and
$$
 p(k)=\prod_{i=0}^{d-1}(k+(d-1)/2-i)^2.
$$
This is a monic even polynomial of degree $2d$, with the empty product equal to one. The positive lattice $\Lambda$ is the positive integers for odd $d$ and the positive half-integers for even $d$. The derivative weights are $p(k)$ for $k\in\Lambda$, $0<k<N$. The extra initial points with $j<d$ have zero weight. For the integer lattice $p(0)=0$.

Define
$$
 Z_+(t)=\sum_{0<k<N}p(k)e^{-tk},\quad
 Z_-(t)=\sum_{0<k<N}p(k)e^{-t(N-k)},\quad t>0 ,
$$
with $k$ on that lattice. Then
$$
 \pi E_{n,d}=\sum_{\pm}\int_0^\infty\sqrt{(\log Z_\pm)''(t)}\,dt . \tag{3}
$$
Indeed, for a Gaussian sum with coefficient vector $v(x)$ the mean zero density is $\|(v/\|v\|)'\|/\pi$. This follows by conditioning on the value zero in the one-point Kac–Rice formula. The joint value and derivative are nondegenerate since the constant and linear coefficients are present. Multiple zeros occur with probability zero by the discriminant, and zero and $\pm1$ are almost surely not roots. Equivalently, on a compact interval the expected number of sign changes along a refining dyadic mesh tends to the expected root count by bounded convergence, since the number of changes is bounded by the degree. The sign-change probability for an adjacent pair is the angle of the two coefficient vectors divided by $\pi$ by rotational symmetry. The limiting angle sum is the arc length of the unit vector, giving the same formula.

Use $x=e^{-t/2}$ and $x=e^{t/2}$ on the positive axis. Common scalar factors in the vector may be discarded. Its squared coordinates are the summands of $Z_\pm$, so the speed in $t$ is half the standard deviation of $k$ or $N-k$ under those weights. This variance equals $(\log Z_\pm)''$. Reflection supplies the factor two, and exhaustion gives (3).

Put $g(t)=1/(2\sinh(t/2))$, $s=Nt$, and introduce
$$
 a(t)=t^D\sum_{k\in\Lambda}p(k)e^{-tk},\qquad
 b_\pm(s,t)=t^D\sum_{\ell=1/2,3/2,\ldots}p(s/t\pm\ell)e^{-t\ell}.
$$
The functions $a,b_\pm$ are analytic and even in $t$ near zero and $b_\pm$ are polynomials in $s$. To see this, $\sum_\ell \ell^r e^{-t\ell}=(-\partial_t)^r g(t)$ and $g$ is odd with a simple pole of residue one. A monomial of degree $2i$ contributes terms involving $s^{2i-r}t^{D-2i+r}(-\partial_t)^r g(t)$, even and regular at zero. For $a$ on the integer lattice use $(e^t-1)^{-1}=\tfrac12\coth(t/2)-\tfrac12$, where the constant is killed because $p(0)=0$.

Removing the far tail in each sum gives exactly
$$
 t^D Z_+(t)=R_+(s,t)=a(t)-e^{-s}b_+(s,t),\qquad
 t^D Z_-(t)=R_-(s,t)=b_-(s,t)-e^{-s}a(t).
 \tag{4}
$$
The second identity uses evenness of $p$ for the extension beyond $N$. At $t=0$,
$$
 R_\pm(s,0)=s^D M_\pm(s),\qquad
 M_+(s)=\int_0^1 x^{2d}e^{-sx}\,dx,\quad
 M_-(s)=\int_0^1(1-x)^{2d}e^{-sx}\,dx .
$$
This also follows by taking the Riemann sum limit in (4) at fixed $s$.

For either sign define $\mathcal D=s\partial_s+t\partial_t$ and
$$
 H(s,t)=\sqrt{D+\mathcal D(\mathcal D-1)\log R(s,t)}.
$$
We only use this expression where the square root and logarithm are real and regular, or by continuous extension. Its contribution to (3) is $\int_0^\infty H(s,hs)\,ds/s$. At $t=0$, $H(s,0)=s\sqrt{(\log M)''(s)}>0$ for $s>0$ by the continuous variance formula.

## 2. Expansion with a uniform error estimate

We record the details since pointwise convergence alone would leave a logarithmically divergent integral. Use $K_*=2m+2$ and $J=K_*-1$ throughout this section.

* For bounded $s$, $H(s,hs)/s$ has an even Taylor expansion in $h$, uniform down to $s=0$. Indeed $R(s,hs)$ is analytic near $(s,h)=(0,0)$. Its coefficients of $s^r$ for $r<D$ vanish for every $h=1/N$ by (4), hence identically by analyticity. After division by $s^D$ the value at $h=0$ is $M(s)$. The second $s$ derivative of the log of this quotient is strictly positive there, uniformly on compact intervals. Its square root is $H(s,hs)/s$.
* For $s\ge1$ and $0\le t\le\delta$ with $\delta>0$ sufficiently small, write $u=1/s$. For $+$ the leading part of $R$ at $u=0$ is $a(t)$. For $-$ first divide $R$ by $s^{2d}$, leaving leading part $t g(t)$. Both are positive near zero. The discarded exponential times any polynomial in $s$ extends smoothly and vanishes to all orders in $u$. In these coordinates $\mathcal D=-u\partial_u+t\partial_t$. The square root at $(u,t)=(0,0)$ equals $\sqrt D$ or $1$, respectively. Together with positivity at $t=0$ and compactness, this gives smoothness including all mixed derivatives for $0\le u\le1$, $|t|\le\delta$, with even dependence on $t$.
* Let $P_j(t)$ be the $u^j$ Taylor coefficients there. On the positive side $P_0=t\sqrt{(\log\sum_{k\in\Lambda}p(k)e^{-tk})''}$ and $P_j=0$ for $j>0$. On the negative side set
$$
 W(h,t)=g(t)^{-1}\sum_{\ell=1/2,3/2,\ldots} h^{2d}p(h^{-1}-\ell)e^{-t\ell},\qquad
 f_j(t)=[h^j]\sqrt{(\log(g(t)W(h,t)))''} .
$$
Here $[h^j]$ extracts a Taylor coefficient and differentiation is at fixed $h$. Then $P_j(t)=t^{j+1} f_j(t)$, by dropping only the flat exponential in (4) and using $h=tu$. In particular $P_0=t g(t)$ on this side.
* For $t\ge\delta$ the corresponding outer expansion has integrated error $O(h^{K_*})$. Indeed, replacing each finite distribution by its infinite positive-lattice or half-lattice extension changes its normalized moments through order two by $O_d((1+N)^{2d+2}e^{-t(N-C_d)})$ for a fixed $C_d$, uniformly in this range with the implied constant also depending on $\delta$. Divide by the first nonzero weight and bound the remaining tails by a geometric series times a polynomial. For the reverse distribution use the first weight of $h^{2d}p(N-\ell)$, which tends to one. The square root of this moment error still integrates to an exponentially small quantity. For the reverse infinite distribution write $q=e^{-t}$. After removing the common $e^{-t/2}$ the moment sums are polynomials in $h$ with coefficients analytic on $0\le q\le e^{-\delta}$. The variance divided by $q$ is analytic there for small $h$, strictly positive at $h=0$ including $q=0$. The standard deviation therefore has a uniform Taylor remainder $O(h^{K_*}e^{-t/2})$. This also proves integrability at infinity of each outer coefficient.

For $s\ge1$ subtract $\sum_{j=0}^J s^{-j}P_j(t)$ from $H(s,t)$, and call the difference $U(s,t)$. By the mixed derivative bound, for $t\le\delta$,
$$
 U(s,t)=\sum_{\substack{0\le k<K_*\\k\ {\rm even}}}t^k U_k(s)
          +O(t^{K_*}s^{-K_*}),\qquad U_k(s)=O(s^{-K_*}) .
$$
At $t=hs$ the integrated error with measure $ds/s$ on $[1,\delta/h]$ is $O(h^{K_*}\log(1/h))$. Extending each Taylor coefficient integral to infinity costs $O(h^{K_*})$. The previous bullet controls the actual difference on the rest of the interval. Thus it remains to expand just
$$
 h^j\int_h^\infty P_j(t)t^{-j-1}\,dt,\qquad 0\le j\le J .
 \tag{5}
$$
Write $p_{jk}=[t^k]P_j(t)$ and $H_k(s)=[t^k]H(s,t)$ for $s>0$. The coefficients in (5) of $h^k$ for $k\ne j$ are $p_{jk}/(j-k)$, and at $k=j$ they are $p_{jj}\log(1/h)+F_j$, with
$$
 F_j=\lim_{\epsilon\downarrow0}\left[
 \int_\epsilon^\infty P_j(t)t^{-j-1}dt
 -\sum_{k<j}\frac{p_{jk}\epsilon^{k-j}}{j-k}
 -p_{jj}\log(1/\epsilon)\right].
$$
These formulas follow by integrating the Taylor polynomial at zero, with remainder $O(h^{K_*})$ since $j<K_*$. Combining terms, the constant coefficient of $h^k$ for even $k<K_*$ on each side is
$$
 F_k+\int_0^1 s^{k-1}H_k(s)\,ds+
 \int_1^\infty s^{k-1}\left(H_k(s)-\sum_{j=0}^k p_{jk}s^{-j}\right)ds
 +\sum_{j<k}\frac{p_{jk}}{j-k}.
 \tag{6}
$$
For $j>k$ the corresponding power integrals cancel. The log coefficient is $p_{kk}$.

## 3. Why the odd powers vanish

Let $\mu=\frac12\coth(t/2)$, so $g^2=\mu^2-1/4$, $\mu'=-g^2$, $g'=-\mu g$. The moments $m_r=(-\partial_t)^r g/g$ are polynomials in $\mu$ by $m_0=1$, $m_{r+1}=\mu m_r+(\mu^2-1/4)\partial_\mu m_r$. Their parity is $r$ modulo two. Consequently $[h^j]W$ has parity $j$ and rational coefficients. The same holds for the coefficients of
$$
 \sum_{j\ge0}h^j f_j/g=
 \sqrt{1+2\mu\,\partial_\mu\log W+(\mu^2-1/4)\partial_\mu^2\log W}.
 \tag{7}
$$
For odd $j$, $f_j=g\mu$ times a polynomial in $g^2$. Its integral from $\epsilon$ to infinity is an odd polynomial in $g(\epsilon)$ and has zero constant Laurent coefficient. Hence $F_j=0$. All other odd contributions vanish by evenness in $t$ or $h$.

For even $j$, $p_{jj}$ on the reverse side is the coefficient of $t^{-1}$ in $f_j$. If $f_j/g=\sum c_{2r}\mu^{2r}$ this is
$$
 \sum_r c_{2r}\binom{2r}{r}/16^r .
$$
Indeed $f_j\,dt=-(f_j/g)\,d\mu/\sqrt{\mu^2-1/4}$ and $\mu$ has a simple pole at zero. Expanding (7) gives
$$
 f_1/g=-2d\mu,\qquad f_2/g=2d(2d-3)\mu^2-d(d-1)/2.
$$
For example the first two nonconstant coefficients of $W$ are $-2d\mu$ and $d(2d-1)(2\mu^2-1/4)$ plus a constant in the second coefficient from the lower term of $p$. This yields $p_{22}=-d/4$. The forward side adds no logarithms of positive order. This proves (2). [Exact symbolic calculations](log_coefficients.py) implement (7) and the residue formula.


## 4. Specializing the constants to the first derivative

For $d=1$ write $R=R(s,0)$, $Q=24s^2[t^2]R(s,t)$. Expansion of (4) gives
$$
\begin{array}{c|cc}
 & R & Q\\ \hline
 + &2-e^{-s}(s^2+2s+2)&e^{-s}s^3(s-2)\\
 - &s^2-2s+2-2e^{-s}&-s^3(s+2).
\end{array}
$$
For example $tg(t)=1-t^2/24+O(t^4)$, $-t^2 g'(t)=1+t^2/24+O(t^4)$, $t^3 g''(t)=2+O(t^4)$, and $a(t)=2+O(t^4)$. Then
$$
 H_0=\sqrt{3+s^2(\log R)''},\qquad H_2=\frac{(Q/R)''}{48 H_0}.
$$
For the second identity, $\mathcal D(\mathcal D-1)$ acting on $t^2 b(s)$ gives $t^2(s^2 b(s))''$.

Set $a_+=\sqrt3$, $a_-=1$, and let $w_+(s)=0$, $w_-(s)=-(1+2/s+6/s^2)/24$. Define
$$
 C_\pm=\int_0^1 H_0\,\frac{ds}{s}+\int_1^\infty(H_0-a_\pm)\frac{ds}{s},
 \qquad
 J_\pm=\int_0^1 s H_2\,ds+\int_1^\infty s(H_2-w_\pm(s))\,ds .
$$
These converge by §2. The constants in (1) are
$$
 \boxed{K=\frac{C_++C_-+\pi/6+(\sqrt3/2)\log12+\log4}{\pi}},
 \quad
 \boxed{L=\frac{J_++J_-+1/16-(\log4)/4}{\pi}} .
 \tag{8}
$$

Here are the finite parts in detail. The positive-side outer standard deviation equals $\sqrt{2\cosh t+1}/\sinh t$. With $y=\sqrt{2\cosh t+1}$ its integral becomes the integral of $3/(y^2-3)+1/(y^2+1)$, giving $F_0=\pi/6+(\sqrt3/2)\log12$. It has $p_{02}=0$. The reverse side has $f_0=g$, $f_1=2g'$, $f_2=-2\mu^2g=-g''-g/4$. Thus $F_0=\log4$ from the primitive $\log\tanh(t/4)$, and $F_2=-1/24-(\log4)/4$ from $g'(\epsilon)+\tfrac14\log\tanh(\epsilon/4)$. Here $p_{02}=-1/24$, $p_{12}=-1/12$, $p_{22}=-1/4$. Equation (6) gives $F_2-p_{02}/2-p_{12}=1/16-(\log4)/4$.

## 5. Numerical certification and independent checks

[certify.py](certify.py) uses python-flint 0.9.0, with complex ball integration and analytic branch checks passed through to every square root. All constants and quadrature endpoints use exact integers or ball arithmetic. At the origin it uses the entire moments $M_j=\int_0^1 x^j w(x)e^{-sx}\,dx$ expressed by Kummer's function. For $w=x^2$ or $(1-x)^2$, respectively, and $\alpha=3$ or $1$, the moments are
$$
 M_j=\frac{(\alpha)_j}{3(4)_j} e^{-s}\,{}_1F_1(4-\alpha\,;\,4+j\,;\,s).
$$
Here $(a)_j$ denotes a rising factorial. The two integrands use $H_0/s=\sqrt{M_2/M_0-(M_1/M_0)^2}$ and $sH_2=(Q/R)''/(48(H_0/s))$, canceling $s^3$ in $Q/R$.

**Exponential truncation.** Beyond $T\ge64$ replace $e^{-s}$ in $R,Q$ and their first two derivatives by zero, denoting such quantities by bars. The following bounds justify the extra ball added to each integral. Set $e=e^{-s}$. For $j=0,1,2$ direct differentiation gives
$$
 R,\bar R\ge1,\quad |R^{(j)}-\bar R^{(j)}|\le2s^2e,\quad
 |Q^{(j)}-\bar Q^{(j)}|\le2s^4e .
$$
For $j=1,2$ the $R^{(j)}/R$ and barred ratios have magnitude at most one. All $Q^{(j)}/R$ and barred ratios have magnitude at most $4s^2$, since $R_-\ge s^2/2$ and the positive numerator is exponentially small. Thus replacing each ratio by its barred value costs at most $4s^2e$ for $R$ and $10s^4e$ for $Q$. Consequently $|H_0^2-\bar H_0^2|\le12s^4e$. The barred squares are $3$ and $3+(4/s-2)/(1-2/s+2/s^2)^2$, both above $3/4$, so all square roots exceed $1/2$. In particular $|\Delta H_0|\le12s^4e$, $|\Delta(1/H_0)|\le48s^4e$.

Writing $b=R'/R$, $c=R''/R$ gives $(Q/R)''=Q''/R-2bQ'/R+(2b^2-c)Q/R$. Its magnitude is at most $24s^2$, and the ratio bounds give a change of at most $200s^4e$. Both integrand errors are therefore below $100s^7e$. Since $\int_T^\infty s^7e^{-s}ds\le2T^7 e^{-T}$ for $T\ge64$, the radius $10^7 T^8 e^{-T}$ used in the code is conservative.

The barred forward tails vanish after subtraction. For the reverse tails put $u=1/s$, $b=1-2u+2u^2$, $r=3+(4u-2)/b^2$, $v=\sqrt r$, $w=1+2u+6u^2$ and
$$
 f=\frac{(2u^2+2u-1)(12u^3-12u^2+4u-1)}{b^3}.
$$
The two tail integrands on $[0,1/T]$ are $(v-1)/u$ and $(w-f/v)/(24u^3)$. The implementation rationalizes these differences and cancels the removable zeros before integration. [check_algebra.py](check_algebra.py) checks the polynomial identities by exact arithmetic.

**Independent test at very large finite degrees.** The [finite-distribution check](independent.md) computes interval enclosures for the two expectations at degrees $2^{192}$ and $2^{193}$ without the limiting integrands. Its estimates agree with both limit values at every one of the 109 decimal places compared. The rigorous enclosures of the limits use the separate tail argument above.

**Reproduction.** The first run below encloses both values between consecutive multiples of $10^{-100}$. The second changes the split and the tail cutoff. [finite_check.py](finite_check.py) independently uses truncated geometric sums through the fourth moment and two Gauss–Legendre orders, without any of the limiting integrands. Its [log](finite_check.log) is a numerical cross-check. In particular the estimate for $L$ at degree $1,048,576$ is $-0.27848254636191674958\ldots$. The last column tending to zero also checks the absence of an order $N^{-3}$ term.

~~~sh
python3 certify.py --digits 100
python3 certify.py --digits 90 --split 3 --cutoff 360
python3 check_algebra.py
python3 log_coefficients.py
python3 finite_check.py
python3 recognition.py --oeis
~~~

The last three scripts use SymPy or mpmath. [recognition.py](recognition.py) reads [certify.log](certify.log). Its [recorded run](recognition.log) found no matching entries for either 16-digit prefix in OEIS and returned the correct control [A093601](https://oeis.org/A093601) for the usual root-count constant. The finite PSLQ tests used degree at most eight or the displayed basis in the script, maximum coefficient $10^6$ and tolerance $10^{-85}$. A negative result in these tests proves neither transcendence nor historical priority.

