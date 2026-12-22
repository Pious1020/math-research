# Independent Mathematical Audit: Sendov's and Phelps–Rodriguez Conjectures for $n=9$

## 1. Executive Verdict

**The parent derivation and [polynomial.py](file:///Users/piousvir/Documents/math/five/05-sendov/polynomial.py) are mathematically sound.** Every identity, sign, majorant inequality, integral coefficient, and positivity certificate holds exactly for $n=9$.

### Audit Notes & Minor Edge Cases Found
1. **Unstated $a=0$ case:** The parent summary starts at $a \in (0, 1)$ together with the boundary proof at $a=1$ via $p''(1)/p'(1)$. For completeness across all $a \in [0, 1]$, the $a=0$ case must be explicitly included (trivial 1-line check: $|p'(0)| = \prod_{j=1}^8 |z_j| \le 1$ vs. $|p'(0)| = 9 \prod_{j=1}^8 |w_j| \ge 9$).
2. **Endpoint $u = 1/2$ in the Möbius split:** In [polynomial.py](file:///Users/piousvir/Documents/math/five/05-sendov/polynomial.py), the charts $u = \frac{l + r v}{1+v}$ with $v \in (0, \infty)$ cover the open intervals $(0, 1/2)$ and $(1/2, 1)$. To cover $u = 1/2$, one simply includes $v = 0$ on the $[1/2, 1]$ chart (where the numerator evaluates to $127 > 0$), or uses our 1-line AM–GM + square proof below which covers all $u \in (0, 1)$ uniformly without splitting.
3. **Regularity at $y = 0$ ($t = 1$) in the Taylor majorant:** In $f_y(u) = (y^2 + u(1-y^2))^{7/2}$, at $y=0$ we have $f_0(u) = u^{7/2}$, whose 4th derivative blows up as $u^{-1/2}$ at $u=0$. However, $f_y \in C^3([0, 1])$ for *all* $y \in [0, 1]$ (since $f_0'''(u) = \frac{105}{8} u^{1/2}$ is continuous and non-decreasing on $[0, 1]$), so Taylor's theorem with integral remainder of order $3$ applies rigorously without requiring $C^4([0, 1])$.
4. **Strict inequality in the Origin step:** Because $x > a$ strictly (from Raw Polar), substituting $x \to a$ in (19) gives a *strict* inequality $1 + 7u < \frac{u}{16} + 72(1-u)\int_0^1 t((1-t)^2 + ut(2-t))^{7/2}\,dt$ (the parent summary wrote $\le$, which is also true, while strict $<$ is immediate).
5. **Re-establishing Tao's (16) and (19) for $n=9$:** Both inequalities in Terence Tao's blog post hold unconditionally for $n=9$ (including when some $z_j = 0$ via singularity removal and $J = \prod_{j=1}^8 z_j q_j = 0$ via the defect lemma and monotonicity in $|J|$). Specifically, condition (35) at $n=9$ reduces to $32a^2 - 13a + 4 > 0$, whose discriminant is $13^2 - 512 = -343 < 0$.

---

## 2. Re-established & Streamlined Proof for $n=9$

**Theorem (Phelps–Rodriguez / Sendov for $n=9$).** *Let $p(z)$ be a monic polynomial of degree $9$ with all roots in $\overline{\mathbb{D}} = \{z \in \mathbb{C} : |z| \le 1\}$, and let $a$ be a root of $p$. Then there exists a critical point $w$ of $p$ with $|a - w| < 1$, unless $|a| = 1$ and $p(z) = z^9 - a^9$.*

### Step 1: Normalization and Boundary Cases ($a = 0$ and $a = 1$)
By rotating $z \mapsto e^{-i\theta}z$, assume $a \in [0, 1]$. Suppose for contradiction (or equality characterization at $a=1$) that all $8$ critical points $w_1, \dots, w_8$ satisfy $|a - w_j| \ge 1$. Write $p(z) = (z-a)\prod_{j=1}^8 (z - z_j)$ with $|z_j| \le 1$, and $p'(z) = 9 \prod_{j=1}^8 (z - a + 1/q_j)$, where $q_j = \frac{1}{a - w_j}$ satisfies $0 < |q_j| \le 1$.

- **Case $a = 0$:** $|p'(0)| = \prod_{j=1}^8 |z_j| \le 1$, whereas $p'(0) = 9 \prod_{j=1}^8 (-w_j)$ gives $|p'(0)| = 9 \prod_{j=1}^8 |0 - w_j| \ge 9$, contradiction.
- **Case $a = 1$ (Meir–Sharma via $p''(1)/p'(1)$):** Since $|1 - w_j| \ge 1$, $p'(1) \neq 0$, so $z_j \neq 1$ for all $j$. Computing $p''(1)/p'(1)$ from the two factorizations of $p'$:
  $$\sum_{j=1}^8 q_j = \frac{p''(1)}{p'(1)} = 2 \sum_{j=1}^8 \frac{1}{1 - z_j}.$$
  Since $|z_j| \le 1$ and $z_j \neq 1$, we have $\operatorname{Re}\frac{1}{1-z_j} = \frac{1 - \operatorname{Re} z_j}{1 - 2\operatorname{Re} z_j + |z_j|^2} \ge \frac{1 - \operatorname{Re} z_j}{2 - 2\operatorname{Re} z_j} = \frac{1}{2}$, while $\operatorname{Re} q_j \le |q_j| \le 1$. Taking real parts yields $8 \ge \sum_{j=1}^8 \operatorname{Re} q_j = 2 \sum_{j=1}^8 \operatorname{Re}\frac{1}{1-z_j} \ge 8$. Equality forces $\operatorname{Re} q_j = 1$ and hence $q_j = 1$, $w_j = 0$ for all $j$, so $p'(z) = 9z^8$ and $p(z) = z^9 - 1$.

### Step 2: Interior Case $a \in (0, 1)$ — Premises (16) and (19)
Let $u := 1 - a^2 \in (0, 1)$ (so $a^2 = 1-u$ and $\alpha := \frac{9-1}{2}(1-a^2) = 4u$), and let $x + iy := \frac{1}{8}\sum_{j=1}^8 q_j$, so $x \in [-1, 1]$ and $|y| \le \sqrt{1-x^2}$. Define $\beta(t) := 1 - 2axt + a^2 t^2 = (1-x^2) + (x-at)^2 > 0$ on $[0, 1]$.

1. **Raw Polar (16):** Computing $p(1/a)/p'(a)$ in both representations gives $\prod_{j=1}^8 \frac{1-az_j}{a-z_j} = \int_0^1 \prod_{j=1}^8 (tu q_j + a)\,dt$. Since $|z_j| \le 1$ and $a \in (0,1)$, $\left|\frac{1-az_j}{a-z_j}\right| \ge 1$. Applying the triangle inequality, AM–GM on the 8 factors, and $|q_j| \le 1$:
   $$1 \le \int_0^1 \left(a^2 + 2 a x u t + u^2 t^2\right)^4 dt. \tag{P}$$

2. **Raw Origin (19):** Integrating $F'(t) = -8a(x+iy)F(t) - \sum_{j=1}^8 a^2 t q_j^2 \prod_{k \neq j}(1 - atq_k)$ for $F(t) = \prod_{j=1}^8 (1 - atq_j)$ and applying Maclaurin's inequality + Cauchy–Schwarz + $|q_j| \le 1$ gives
   $$1 \le \left|F(1) + 8a(x+iy)\int_0^1 F(t)\,dt\right| + 8a^2 \int_0^1 t \beta(t)^{7/2}\,dt.$$
   Using the origin identities (9)–(10), the conjugate centroid identity (7), the defect lemma on $(z_1,\dots,z_8,\overline{q_1},\dots,\overline{q_8})$ to bound $J \sum_{j=1}^8 (\frac{8}{9}\frac{1}{z_j} + q_j) = \frac{64}{9}aJ + O_\le(1-|J|^2)$, monotonicity in $|J| \in [0, 1]$ (valid at $n=9$ since $\left|\frac{8a^2 + 1 - a(x+iy)}{9}\right| \ge \frac{8a^2 + 1 - a}{9} > \frac{2a}{8}$ as $32a^2 - 13a + 4 > 0$), and $|s + i\tau| \le s + \frac{\tau^2}{2s}$ with $s = \frac{8a^2 + 1 - ax}{9} \ge \frac{8a^2}{9}$ and $|\tau| \le \frac{a\sqrt{1-x^2}}{9}$, we obtain (19) at $n=9$:
   $$8u + ax \le \frac{1-x^2}{16} + 72(1-u) \int_0^1 t \beta(t)^{7/2}\,dt. \tag{O}$$

### Step 3: Elementary 3-Line Proof that $x > a$ (Simplifying Polar)
Assume for contradiction that $x \le a$. Since $x \ge -1$, for all $t \in [0, 1]$ we have $a^2 + 2axut + u^2 t^2 \ge (a - ut)^2 \ge 0$, and $x \le a$ gives
$$0 \le a^2 + 2axut + u^2 t^2 \le (1-u) + 2(1-u)ut + u^2 t^2 \le 1 - u + (2u - u^2)t,$$
using only $t^2 \le t$ on $[0, 1]$ (with strict inequality on $(0, 1)$). Integrating the 4th power directly via the power rule gives:
$$1 \le \int_0^1 (1 - u + u(2-u)t)^4\,dt = \frac{(1 + u - u^2)^5 - (1-u)^5}{5u(2-u)}.$$
Rearranging the difference yields the exact identity:
$$1 - \frac{(1 + u - u^2)^5 - (1-u)^5}{5u(2-u)} = \frac{u^3(2-u)\big(5 + 2u - 3u^2 - u^3 + u^4\big)}{5}.$$
For $u \in (0, 1)$, $5 + 2u - 3u^2 - u^3 + u^4 > 5 - 3 - 1 = 1 > 0$, so the integral is strictly less than $1$, contradicting $(\mathrm{P})$. Hence **$x > a$**.

*(Note: This bypasses expanding the degree-$8$ polynomial in $u$ and the Möbius substitution $u = \frac{v}{1+v}$ used in [polynomial.py](file:///Users/piousvir/Documents/math/five/05-sendov/polynomial.py), though that computation is also completely exact.)*

### Step 4: Origin Reduction at $x > a$ and Cubic Majorant
Since $x > a > 0$:
- $8u + ax > 8u + a^2 = 1 + 7u$,
- $\frac{1-x^2}{16} < \frac{1-a^2}{16} = \frac{u}{16}$,
- $0 < \beta(t) = 1 - 2axt + a^2 t^2 < 1 - 2a^2 t + a^2 t^2 = (1-t)^2 + u t(2-t)$ for all $t \in (0, 1]$.

Substituting into $(\mathrm{O})$ gives:
$$1 + 7u < \frac{u}{16} + 72(1-u) \int_0^1 t\big((1-t)^2 + u t(2-t)\big)^{7/2}\,dt.$$

Write $y := 1 - t \in [0, 1]$ so $1 - y^2 = t(2-t) \in [0, 1]$, and let $f_y(u) := (y^2 + u(1-y^2))^{7/2}$ for $u \in [0, 1]$. Since $f_y \in C^3([0, 1])$ and
$$f_y'''(u) = \frac{105}{8}(1-y^2)^3 \big(y^2 + u(1-y^2)\big)^{1/2}$$
is continuous and non-decreasing in $u \in [0, 1]$, Taylor's theorem with integral remainder gives, for $u \in (0, 1]$:
$$\frac{f_y(u) - f_y(0) - f_y'(0)u - \frac{1}{2}f_y''(0)u^2}{u^3} = \int_0^1 \frac{(1-v)^2}{2} f_y'''(uv)\,dv \le \int_0^1 \frac{(1-v)^2}{2} f_y'''(v)\,dv = f_y(1) - f_y(0) - f_y'(0) - \frac{1}{2}f_y''(0).$$
Thus for all $t \in [0, 1]$ and $u \in [0, 1]$,
$$\big((1-t)^2 + ut(2-t)\big)^{7/2} \le p_0(t) + p_1(t)u + p_2(t)u^2 + p_3(t)u^3,$$
where $p_0 = y^7$, $p_1 = \frac{7}{2}y^5(1-y^2)$, $p_2 = \frac{35}{8}y^3(1-y^2)^2$, and $p_3 = 1 - p_0 - p_1 - p_2$. Integrating $72 \int_0^1 t p_k(t)\,dt = 72\int_0^1 (1-y)p_k(1-y)\,dy$ yields:
- $c_0 = 72\left(\frac{1}{8\cdot 9}\right) = 1$,
- $c_1 = 252\left(\frac{1}{6} - \frac{1}{7} - \frac{1}{8} + \frac{1}{9}\right) = \frac{5}{2}$,
- $c_2 = 315\left(\frac{1}{20} - \frac{2}{42} + \frac{1}{72}\right) = \frac{41}{8}$,
- $c_3 = 72\left(\frac{1}{2}\right) - c_0 - c_1 - c_2 = 36 - 1 - \frac{5}{2} - \frac{41}{8} = \frac{219}{8}$.

Hence
$$1 + 7u < \frac{u}{16} + (1-u)\left(1 + \frac{5}{2}u + \frac{41}{8}u^2 + \frac{219}{8}u^3\right),$$
which rearranges to
$$\frac{u(438 u^3 - 356 u^2 - 42 u + 87)}{16} < 0.$$

### Step 5: 1-Line Positivity Proof (Replacing Interval Splitting)
For all $u \in (0, 1)$ (in fact for all $u \ge 0$), by 3-term AM–GM ($219^2 \cdot 74 = 3{,}549{,}114 > 3{,}511{,}808 = 152^3$):
$$219u^3 + 219u^3 + 74 \ge 3\left(219^2 \cdot 74\right)^{1/3} u^2 > 456 u^2,$$
and therefore
$$438 u^3 - 356 u^2 - 42 u + 87 > (456 u^2 - 74) - 356 u^2 - 42 u + 87 = 100 u^2 - 42 u + 13 = \left(10u - \frac{21}{10}\right)^2 + \frac{859}{100} > 0,$$
a contradiction. This proves the theorem for $n=9$. $\blacksquare$

---

## 3. Sharpened Bounds & Alternative Majorants

All items below are verified in [verify_audit.py](file:///Users/piousvir/Documents/math/five/05-sendov/agy-audit/verify_audit.py).

1. **Sharpened Polar bound ($ax > 1 - \frac{5}{6}u$) allowing a *quadratic* majorant in Origin:**
   - Substituting $ax = 1 - \frac{5}{6}u$ (equivalently $x = \frac{1 + 5a^2}{6a}$) into Raw Polar $(\mathrm{P})$ and applying $u = \frac{v}{1+v}$ gives:
     $$1 - \int_0^1 \left(1 - u + 2\left(1 - \tfrac{5}{6}u\right)ut + u^2 t^2\right)^4 dt = \frac{v^3(3401v^5 + 21612v^4 + 54096v^3 + 65520v^2 + 36540v + 7560)}{5670(v+1)^8} > 0$$
     for all $v > 0$, proving $ax > 1 - \frac{5}{6}u$ (this slope $\frac{5}{6}$ is best possible among linear bounds $ax > 1 - c_1 u$, since the $u^2$ coefficient is $4c_1 - \frac{10}{3}$).
   - **Immediate consequence:** Since $x \le 1$, we need $a \ge ax > 1 - \frac{5}{6}(1-a^2)$, so $a > \frac{1}{5}$ ($u < \frac{24}{25}$) from Polar alone. (Numerically, testing $x=1$ directly in $(\mathrm{P})$ rules out $u > 0.806490$, i.e., $a < 0.439898$.)
   - **Quadratic majorant in Origin:** Using $ax > 1 - \frac{5}{6}u$ gives $8u + ax > 1 + \frac{43}{6}u$ and $\beta(t) < (1-t)^2 + u t(\frac{5}{3} - t)$. Because the second derivative of $g(u) = ((1-t)^2 + u t(\frac{5}{3}-t))^{7/2}$ is non-decreasing, a **degree-2** majorant $g(0) + g'(0)u + (g_1^*(t) - g(0) - g'(0))u^2$ (using $\sqrt{1 - t/3} \le 1 - t/6$ at $u=1$ so $g(1) \le (1-t/3)^3(1-t/6)$) yields $72\int_0^1 t \beta(t)^{7/2} dt < 1 + 2u + \frac{344}{27}u^2$ and margin
     $$\frac{u(5504 u^2 - 4640 u + 2637)}{432} > 0,$$
     where the quadratic has discriminant $-36{,}526{,}592 < 0$ (strictly positive for all $u \in \mathbb{R}$).

2. **Sharper Degree-4 Hermite Majorant at $x=a$:**
   - Since $f_y^{(5)}(u) = -\frac{945}{32}(1-y^2)^5 (y^2 + u(1-y^2))^{-3/2} \le 0$ for all $u \in (0, 1]$, the degree-4 polynomial matching $f_y(0), f_y'(0), \frac{1}{2}f_y''(0), f_y(1), f_y'(1)$ has error $\frac{f_y^{(5)}(\xi)}{120} u^3(u-1)^2 \le 0$, giving a tighter upper bound $1 + \frac{5}{2}u + \frac{41}{8}u^2 + \frac{69}{4}u^3 + \frac{81}{8}u^4$ and margin $\frac{u(162 u^4 + 114 u^3 - 194 u^2 - 42 u + 87)}{16}$ (minimum of $16\cdot \text{gap}/u$ on $(0,1)$ rises from $28.239$ to $37.486$, vs. exact numerical integral minimum $38.364$).
