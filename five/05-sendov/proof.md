# Sendov in degree nine, with an explicit interior bound

Let $p\in\mathbb C[X]$ have degree nine with all roots in the closed unit disk. For a root $a$ define
$$d_p(a)=\min_{p'(w)=0}|w-a|,\qquad \kappa=98/681.$$

**Result.** We have $d_p(a)\le1$, with equality precisely when $|a|=1$ and $p(X)=c(X^9-a^9)$ for $c\ne0$. For $|a|<1$ the quantitative argument below gives
$$d_p(a)^2<1-\kappa(1-|a|^2). \tag{1}$$
No optimality of $\kappa$ is claimed. At $a=0$ the sharp stronger estimate is $d_p(0)\le9^{-1/8}$, attained by $X^9-X$.

The degree-nine argument adapts the polar and origin inequalities in [Tao's exposition, Propositions 10 and 11](https://terrytao.wordpress.com/2026/08/12/a-digestion-of-the-proof-of-sendovs-conjecture/). We derive them with a radius parameter and use polynomial inequalities throughout the last step. Section 5 proves the unscaled assertion and section 6 proves (1). [SendovNine.lean](../lean/SendovNine.lean) checks the full unscaled result and equality classification. It includes the needed analytic, factorization and rotation lemmas adapted from [Tao's Apache-2.0 Lean formalization](https://github.com/teorth/sendov/tree/1ddea92d89f951a0a7cbbffa6c267cf7e6640b1d) and a separate degree-nine scalar proof. See [license](../lean/SendovNine.LICENSE) and [axiom output](lean-axioms.log). The quantitative extension uses the rational certificates in [radial.py](radial.py), outside Lean.

## 1. Falsification and exact checks of selected configurations

Rotation makes $a$ real in $[0,1]$. The [search](search.py) put the eight remaining roots in polar coordinates, constrained their moduli by box bounds, and used random perturbations followed by L-BFGS-B on four progressively less smoothed versions of the minimum squared critical distance. At simple critical points disjoint from the roots it used implicit differentiation of $\sum_j(w-z_j)^{-1}=0$. The derivative with respect to $z_i$ is $(w-z_i)^{-2}/\sum_j(w-z_j)^{-2}$. Singular numerical gradients are discarded. [The batch run](batch.py) used 84 seeds, 100 starts each and three perturbations after each start. Its [log](batch.log) records 28,920,716 objective evaluations. No violation appeared. An independent [epigraph search](sonnet-polish/sendov9_epi.py) and a [critical-point search](agy-critical/core.py) used other parameterizations.

For each of the 84 batch winners, [validate.py](validate.py) put nearby roots on a grid of denominator $M=10^{50}$, checking their norms exactly. Write $Z_j$ for their Gaussian integer numerators. For each proposed critical center $w$ in the same integer scale, let $\sum c_i T^i$ be the derivative in $T$ of $\prod_j(T+w-Z_j)$. On $|T|=R_0=10^{24}$ the test
$$
 R_0\max(|\Re c_1|,|\Im c_1|)
 > \sum_{i\ne1} R_0^i(|\Re c_i|+|\Im c_i|)
$$
allows Rouché's theorem with $c_1T$. All eight disks per configuration are disjoint, so this locates all eight derivative roots within $10^{-26}$ of their respective centers. All [672 tests](certificates.json) pass. The largest distance in these 84 rounded configurations is in $(0.93774698601396799420460564,0.93774698601396799420460568)$ at $a=0.999$.

These are local searches. Coincident critical points cause poor numerical conditioning. For example, for **every** $0\le a\le1$, put $b=(1-a)/2$. The polynomial $(X+b)^9-(a+b)^9$ has roots of modulus at most $a+2b=1$ and only one distinct critical point, $-b$. Thus $d_p(a)=(1+a)/2$, already $0.9995$ at $a=0.999$ and exactly 1 at $a=1$. Neither the search nor rounding is needed for the proof.

## 2. Normalization and endpoints

After rotation divide by the leading coefficient. A multiple chosen root has distance zero. Otherwise write
$$p(X)=(X-a)\prod_{j=1}^8(X-z_j),\qquad p'(X)=9\prod_{j=1}^8(X-w_j),$$
counting multiplicities. At the origin $9d_p(0)^8\le|p'(0)|=\prod |z_j|\le1$. This implies (1) there, since $(1-\kappa)^4>1/9$. For $X^9-X$ the eight critical points all have modulus $9^{-1/8}$.

At $a=1$, suppose all critical distances are at least one. Comparing the two formulas for $p''(1)/p'(1)$ gives
$$\sum_j(1-w_j)^{-1}=2\sum_j(1-z_j)^{-1}.$$
Each summand on the left has modulus at most one. On the right $2\Re(1-z)^{-1}\ge1$ since $2(1-\Re z)-|1-z|^2=1-|z|^2\ge0$. Hence all the left summands have real part one and equal one. Thus $w_j=0$ for all $j$, and $p(1)=0$ gives $p=X^9-1$. Conversely this polynomial realizes equality. Undoing the rotation and leading coefficient gives precisely the claimed form.

## 3. Two necessary inequalities

Fix $0<a<1$ and $R$ with $R^2=1-ku$, where $u=1-a^2$ and $k$ is either 0 or $\kappa$. Suppose every $|w_j-a|\ge R$. Use
$$
 A=a^2,\quad T=R^2,\quad q_j=R/(a-w_j),\quad
 m=\tfrac18\sum_j q_j=x+iy,\quad b=ax/R,\quad C=9T-8.
$$
Then $0<|q_j|\le1$, $|m|\le1$, $0<a/R<1$, $R>8/9$, and $C^2\le T$ since $T-C^2=ku(17-81ku)\ge0$. In particular $b\le1$. Define $\beta(t)=1-2bt+(A/T)t^2$, nonnegative by $b^2\le A/T$.

**Polar inequality.** Integrate the derivative from $a$ to $1/a$ and divide by $(1/a-a)p'(a)$, evaluating the left side by the roots of $p$. Multiplying by $a^8$ gives
$$
 \prod_j\frac{1-az_j}{a-z_j}=\int_0^1\prod_j(a+(u/R)tq_j)\,dt.
$$
The squared numerator modulus minus the squared denominator modulus in each factor is $u(1-|z_j|^2)\ge0$. Taking absolute values and applying arithmetic-geometric mean to the eight squared moduli gives
$$
 1\le\int_0^1(A+2but+u^2t^2/T)^4\,dt. \tag{2}
$$
The expression inside the fourth power is nonnegative since it dominates the mean of the squared moduli.

**Origin inequality.** Put $F(t)=\prod_j(1-(a/R)tq_j)$, $J=\prod_j z_jq_j$ and $W=1+8A-C(a/R)m$. Evaluating $p(0)$ by integration and $p'(0)$ by differentiation gives
$$
 9R^8\int_0^1 F=J,\qquad 9R^8 F(1)=J\left(1+a\sum_j1/z_j\right). \tag{3}
$$
If $z_j=0$, the product $J/z_j$ denotes the product with that **one** factor removed. These formulas are polynomial identities after cancellation, valid also for several zeros.

The product rule gives
$$
 F'(t)+8(a/R)m F(t)
 =-(a/R)^2 t\sum_j q_j^2\prod_{i\ne j}(1-(a/R)tq_i).
$$
For eight nonnegative numbers $s_i$, $\sum_j\prod_{i\ne j}s_i\le8(\sum s_i^2/8)^{7/2}$. Indeed replacing two entries by their arithmetic mean preserves their sum and increases their product, so the seventh elementary symmetric sum cannot decrease. On the compact simplex of a fixed sum take a maximizer with least sum of squares. Any unequal pair could be averaged, contradicting minimality. Evaluate at equal entries and apply the root-mean-square inequality. Here the mean square of the eight factor moduli is at most $\beta(t)$. Integrating and using $F(0)=1$ yields
$$
 1\le\left|F(1)+8(a/R)m\int_0^1F\right|
       +8(A/T)\int_0^1t\beta(t)^{7/2}\,dt. \tag{4}
$$

## 4. Controlling the product error

For moduli $r_i\in[0,1]$, the following estimate holds with empty products equal to 1,
$$
 \sum_i(1-r_i^2)\prod_{j\ne i}r_j\le1-\prod_j r_j^2.
$$
To add an entry $s$ to a list of product $r$, the difference between the new right side and the old upper bound after the addition is $1-r^2s^2-s(1-r^2)-r(1-s^2)=(1-r)(1-s)(1-rs)\ge0$. This also proves the zero cases directly.

Comparing the next-to-leading coefficients of $p'$ gives $\sum z_j=8a-(9R/8)\sum 1/q_j$. Conjugate, then replace $\bar z_j$ by $1/z_j$ and $1/\bar q_j$ by $q_j$, always multiplying by $J$. The two errors together have magnitude at most $(9R/8)(1-|J|^2)$ by the estimate on all sixteen moduli, since $9R/8\ge1$. Hence
$$
 \left|J\Big(\sum_j 1/z_j -8a+9Rm\Big)\right|\le(9R/8)(1-|J|^2).
$$
From (3), the first term of (4) times $9R^8$ is at most
$$
 |J||W|+(9aR/8)(1-|J|^2)\le |W|.
$$
Indeed $|W|\ge\Re W\ge1+8a^2-a>9a/4\ge9aR/4$, since $32a^2-13a+4>0$. The last inequality follows by factoring $1-|J|$ and using $1+|J|\le2$. Thus
$$
 9T^4\le |W|+72 A T^3\int_0^1 t\beta(t)^{7/2}\,dt. \tag{5}
$$
Also $\Re W\ge8a^2>0$. Squaring shows $|s+it|\le s+t^2/(2s)$ for $s>0$. Therefore
$$
 |W|\le1+8A-Cb+\frac{C^2}{16T}y^2\le1+8A-Cb+\frac{1-x^2}{16}. \tag{6}
$$

## 5. The degree-nine proof checked in Lean

First put $k=0$, so $T=1$ and $C=1$. If $x\le a$, then $b\le A$. In (2) replace $b$ by $A$. The loss from one in that upper bound equals
$$
 \frac{u^2}{315}\sum_{i=0}^6 c_i u^i(1-u)^{6-i},\qquad
 (c_0,\dots,c_6)=(210,1890,5985,8610,5922,2025,280),
$$
by integrating the fourth power. This is positive. Thus $x>a$. By (5) and (6),
$$
 1+7u\le u/16+72(1-u)\int_0^1 t\big((1-t)^2+ut(2-t)\big)^{7/2}\,dt. \tag{7}
$$

For $Y,d\ge0$ write $f(s)=(Y+sd)^{7/2}$ and $P_2(s)=Y^{7/2}+\tfrac72Y^{5/2}ds+\tfrac{35}8Y^{3/2}d^2s^2$. For $0\le s\le1$,
$$
 f(s)\le P_2(s)+s^3(f(1)-P_2(1)). \tag{8}
$$
Indeed $f'''(s)=\tfrac{105}8d^3\sqrt{Y+sd}$ is continuous and increasing, even at $Y=0$. The quotient $(f(s)-P_2(s))/s^3$ for $s>0$ is $\tfrac12\int_0^1(1-v)^2 f'''(sv)\,dv$, so is nondecreasing. At $s=0$ equality is immediate. The Lean proof verifies the special case by factoring the difference after setting $z=\sqrt{Y+sd}$ and $y=1-t$.

Use $Y=(1-t)^2$, $d=t(2-t)$, $s=u$, so $f(1)=1$. Integration of the upper bound times $72t$ gives $M(u)=1+5u/2+41u^2/8+219u^3/8$. The difference between the left side of (7) and its upper bound is, with $v=1-u$,
$$
 1+7u-u/16-(1-u)M(u)=
 \frac u{16}\left[u\left(100(u-v)^2+27u^2+21uv+119v^2\right)+87v^3\right]>0.
$$
This contradiction proves the claim in the open disk. Section 2 handles the boundary and gives the exact equality set.

## 6. A quantitative exclusion in the open disk

Now use $k=\kappa=98/681$ and $T=1-ku$. All the estimates through (6) hold with this choice. Set
$$h=1-\tfrac56u+\tfrac1{14}u^2.$$
We have $0<h<1$. We claim $b>h$. Otherwise the right side of (2) is bounded above by its value at $b=h$ since the bases are nonnegative. The following polynomial of degree 13 is positive on $[0,1]$, as verified below,
$$
 P(u)=\frac{T^4-\int_0^1\left(T(A+2hut)+u^2t^2\right)^4\,dt}{u^3}.
$$
Thus the proposed upper bound is $1-u^3P(u)/T^4<1$, contradicting (2).

Since $b>h$, $x^2>h^2T/A\ge h^2(1+(1-k)u)$. To control the other occurrence of $b$, note that $C=1-9ku$ can be negative. The polynomial $C+(9k-1)u^4$ is nonnegative on $[0,1]$ since its value at one is zero and its derivative is at most $27k-4<0$. With $0<b-h\le1-h$ this gives $C(b-h)\ge-(9k-1)u^4(1-h)$. Equation (6) now yields
$$
 |W|\le W_0+B,\qquad
 W_0=1+8A-Ch+(9k-1)u^4(1-h),\qquad B=\frac{1-h^2(1+(1-k)u)}{16}.
$$

As $A/T=1-(1-k)u/T\le1-(1-k)u$, we have
$$
 0\le\beta(t)\le Y+ud,\qquad Y=(1-t)^2,\quad
 d=t\left(\tfrac53-\tfrac u7-(1-k)t\right)\ge0.
$$
Fix $u,t$ and keep $d$ constant while applying (8) in the auxiliary variable $s$, then evaluate at $s=u$. Write $D=Y+d$ and use $\sqrt D\le(1+D)/2$. With
$$
 P_0=(1-t)^7,\qquad P_1=\tfrac72(1-t)^5d,\qquad P_2=\tfrac{35}8(1-t)^3d^2
$$
we get $72\int_0^1t\beta(t)^{7/2}\,dt\le J_*(u)$, where
$$
 J_*(u)=72\int_0^1 t\left[P_0+uP_1+u^2P_2+
 u^3\left(\tfrac12D^3(1+D)-P_0-P_1-P_2\right)\right]\,dt .
$$
Consequently (5) would imply
$$
 O(u)=\frac{9T^4-W_0-B-AT^3J_*(u)}{u^2}\le0.
$$
This polynomial of degree nine is positive, a contradiction. The coefficient of $u$ in the numerator before fixing $k$ is $(98-681k)/16$, which motivates the choice of $k$.

**Certificates of both polynomial signs.** [radial.py](radial.py) integrates monomials over the rationals, verifies both cancellations at zero, and constructs the following exact test for a polynomial $p$ of degree $m$ on $[l,r]$. Expand
$$
 (1+v)^m p((l+rv)/(1+v)).
$$
The coefficients after clearing positive denominators are in [radial.json](radial.json), lowest degree first. All 14 for $P$ on $[0,1]$ and all 10 for $O$ on each of $[0,1/2]$, $[1/2,1]$ are strictly positive. The substitution with $v\ge0$ covers $[l,r)$ and the leading coefficient before clearing denominators equals $p(r)$. A second check evaluates each transformed polynomial at $m+1$ distinct integer arguments using rational arithmetic. Run the script with Python and SymPy to regenerate all three records. This proves (1) together with the center case in section 2.
