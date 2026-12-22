# Independent check using finite Gaussian polynomials of huge degree

The [original derivation](critical-points.md) gives a proof of the limiting expansion and [interval bounds for its two constants](certify.log). The computation here uses only finite distributions to check those numbers. It does not integrate any of the limiting functions $R,Q,H$ or the compactified tails. Two finite degrees cannot by themselves prove an asymptotic formula.

**Outcome.** The independent estimates agree with the interval values of both $K$ and $L$ to every one of the 109 decimal places tested. The direct finite expectations have interval radii below $10^{-232}$. The [full log](finite_balls.log) includes the following shorter display, with each expectation rounded.

| Degree | Expected number of real critical points |
|---|---|
| $2$ | $1$ exactly |
| $2^{192}$ | $116.03196112108795801119$ |
| $2^{193}$ | $116.63474879066345370319$ |

## Finite identity

The coefficient vector for $P_n'(x)$ has coordinates $(j+1)x^j$ for $0\le j<n$. On the positive axis use $x=e^{-t/2}$ for the part inside the unit interval and $x=e^{t/2}$ with reversed coordinates for the other part. The normalized Gaussian-vector length formula of §1 in the original derivation gives
$$
 \pi E_{n,1}=\int_0^\infty (\sigma_+(t)+\sigma_-(t))\,dt.
$$
Here $\sigma_\pm$ are the standard deviations of $j$ with weights $(j+1)^2 e^{-tj}$ and $(1-j/n)^2 e^{-tj}$, respectively. The proof needs only rotational invariance of a standard Gaussian vector and the fact that a nonzero polynomial has at most its degree many ordinary roots. Multiple roots have probability zero. The finite expectation is independent of the large-$n$ expansion.

For $s=nt\le8$, set $E(s)=\int_0^1 e^{-sx}\,dx$. The exact identity
$$ \frac{E(s)}{E(s/n)}=\frac1n\sum_{j=0}^{n-1}e^{-sj/n} $$
includes $s=0$ by continuity. Differentiate the product of this ratio with $E(s/n)$ up to order four and solve successively for the signed derivatives of the ratio. This gives the first five moments of $j/n$ before introducing the quadratic weights. Kummer's formula gives
$$ e^s(-\partial_s)^r E(s)=\frac{\,{}_1F_1(1;r+2;s)}{r+1}. $$
In the computation the two common exponential factors are left in place. They multiply every moment by the same nonzero scalar and cancel in the variance.

Here is the complex bound used for the integrator near zero. For $X=j/n$ and positive weights $c_j$, put $w_j=c_j e^{-sX}$, $Z=\sum w_j$, and
$$ U=\sum_{i<j} w_i w_j ((i-j)/n)^2. $$
The complex variance is $U/Z^2$. For $|\Im s|<1$, the summands of $Z$ have phases in an interval of length $|\Im s|$ starting or ending at zero. The summands of $U$ lie in the doubled interval. Thus both are nonzero and the argument of the quotient is bounded in absolute value by $2|\Im s|<\pi$. Its principal square root is analytic. Moreover $|Z|\ge\cos(1/2)\sum |w_j|$ and $|U|\le(\sum |w_j|)^2/2$. The magnitude of each standard deviation of $X$ is below one. This proves the square enclosure of radius two for their sum, including every complex rectangle on which the short analytic bound is used.

For $s\ge8$ let $q=e^{-t}$, $x=1-q$, $z=nx$, $e=q^n$. Direct summation gives
$$
 \begin{aligned}
 P&=x^3\sum_{j<n}(j+1)^2 q^j=1+q-e(z^2+2z+1+q),\\
 R&=x\sum_{j<n}(1-j/n)^2 q^j=1-2q/z+q(1+q)(1-e)/z^2 .
 \end{aligned}
$$
Each variance is the second derivative of the logarithm of its unnormalized sum. Use $D_1=x\partial_t$ and $D_2=x^2\partial_t^2=D_1^2-qD_1$ to evaluate
$$
 x^2\sigma_+^2=3q+D_2 P/P-(D_1P/P)^2,\qquad
 x^2\sigma_-^2=q+D_2 R/R-(D_1R/R)^2.
$$
[finite_algebra.py](finite_algebra.py) checks the closed forms and all differentiated polynomials. The [numerical program](finite_balls.py) additionally compares the two expressions with direct finite sums at 15 test points. Integration uses complex balls with the branch check enabled. On $t\ge T\ge\log 2$, the normalizing sums each contain the term one, so each variance is at most
$$ e^{-t}\sum_{j\ge1}j^2(j+1)^2\,2^{1-j}=416 e^{-t}. $$
In particular a radius $128e^{-T/2}$ bounds the omitted part before division by $\pi$.

## Comparison

At the two degrees write $N=n+1/2$ and
$$
 r_N=E_{n,1}-\frac{1+\sqrt3}{\pi}\log N+\frac{\log N}{4\pi N^2}.
$$
For the two values $N<M$ estimate $K$ by $(M^2r_M-N^2r_N)/(M^2-N^2)$ and $L$ by $(r_N-r_M)/(N^{-2}-M^{-2})$. The recorded reference values enter only after both estimates have been computed. The derivative-polynomial expansion predicts errors of orders $N^{-4}\log N$ and $N^{-2}\log N$ respectively. These are deterministic comparisons of finite quantities. The rigorous **limit** enclosures come from the separate proof and [certify.py](certify.py).

For reproduction run `python3 finite_algebra.py` with SymPy, then `python3 finite_balls.py` with python-flint. The recorded runs use python-flint 0.9.0.
