# Fixed factors in the shifted divisor-sum problem

Write $\sigma$ for the sum of positive divisors, $I(n)=\sigma(n)/n$, and let $h,k$ be positive integers. [Fatehizadeh and Luca, Conjecture 5.4](https://arxiv.org/abs/2609.04980) asks for infinitely many $n$ such that
$$
 \sigma(n+h)=k\sigma(n). \tag{1}
$$

**Result.** The elementary restrictions on the two fixed factors are sufficient to construct an admissible four-prime family. Thus, under Dickson's conjecture, they characterize exactly when a construction with fixed factors and moving polynomial prime factors is possible. The construction and admissibility proof are unconditional. Infinitude in (1) is still unproved in general.

**Expanded results.** The [multiperfect-number argument](multiperfect/proof.md) gives an unconditional example for every multiplier from 1 to 10 at shift one, and for all ten multipliers simultaneously on a set of shifts of density greater than 9.28%. In the grid up to shift 64 and multiplier 6 we now have 270 admissible families, including 257 pairs with explicit solutions.

## 1. The necessary conditions

Let $A,B$ be fixed positive integers. Define $g=\gcd(A,B)$, $a=A/g$, $b=B/g$. Suppose along a sequence of solutions tending to infinity we have
$$
 n=AU,\quad n+h=BV,
$$
where the least prime factors of $U,V$ tend to infinity and $I(U),I(V)\to1$. In particular these hypotheses hold if $U,V$ are products of a bounded number of moving prime powers. Indeed $1\le I(p^e)\le1+1/(p-1)$ for every $e\ge1$. They hold in a polynomial prime-tuple family with all constant factors absorbed into $A,B$.

For all sufficiently large terms, $U,V$ are coprime to $2AB$. Necessarily
$$
 g\mid h,\qquad H=h/g,\qquad
 \gcd(H,ab)=1,\qquad H\equiv b-a\pmod 2,\qquad
 A\sigma(B)=kB\sigma(A). \tag{2}
$$
The first condition follows by subtraction. Reduce $bV-aU=H$ modulo primes dividing $ab$, then modulo 2, for the next two. For the last equality use multiplicativity and take limits in $k=(1+h/n)I(n+h)/I(n)$.

At $h=1$ we have $\gcd(A,B)=1$. Thus $B$ divides $\sigma(B)$ and $I(B)=m$ is an integer with $m\ge k$, $I(A)=m/k$. Moreover $A,B$ have opposite parity. For $(h,k)=(1,1)$ both must be coprime $m$-perfect numbers with $m\ge2$, one odd. The last inequality follows since the even one has abundancy strictly larger than one. Conversely any such opposite-parity coprime pair satisfies (2). These restrictions apply to the displayed class of sequences only.

## 2. Constructing the forms from (2)

An ordered list of linear polynomials with positive integer slopes is **admissible** if for each prime $p$ there is a parameter modulo $p$ for which none vanishes. We use distinct primitive polynomials. Dickson's conjecture asserts that such a list takes simultaneous prime values infinitely often.

**Main case $a\ne b$.** Set $c=6ab|a-b|H$, $x=b(ac-1)$, $y=a(bc-1)$ and $D=H+a-b$. Both $x,y$ are positive. Their difference $x-y=a-b$ shows that a prime dividing both would divide $c$ and then both $a,b$, impossible. Choose one integral solution of $xu-yw=D$. All solutions are
$$
 u=u_0+yt,\qquad w=w_0+xt\qquad(t\in\mathbb Z).
$$
Use the four forms
$$
 P_1=bcu-1,\quad P_2=w-1,\quad Q_1=u-1,\quad Q_2=acw-1.
$$
They have positive distinct slopes. In fact $x\ne y$, both $bcy$ and $acx$ exceed $\max(x,y)$ by the formulas for $x,y$ and $c\ge 2$, and $bcy-acx=abc^2(b-a)\ne0$.

Direct expansion gives the polynomial identities
$$
 B Q_1Q_2-A P_1P_2=g(xu-yw+b-a)=h,\qquad
 A(P_1+1)(P_2+1)=B(Q_1+1)(Q_2+1). \tag{3}
$$
When the values are distinct primes larger than $AB$, putting $n=AP_1P_2$ gives (1) by (2), (3) and $\sigma(p)=p+1$. Only finitely many parameter values need be excluded for distinctness and size.

**Local tests for every prime.** Because $x,y$ are coprime the parametrization modulo $p$ traverses all $p$ solutions of $xu-yw=D$ over $\mathbb F_p$. No form is identically zero modulo $p$.

* If $p\nmid xy$, both $u,w$ vary, so each form is nonconstant or the constant $-1$.
* If $p\mid x$, then $w=1+H/(a-b)$ modulo $p$ since $x-y=a-b$ and $-y$ is a unit. If $p\mid b$, then $p\nmid H$ and $c=0$ modulo $p$. Hence $w-1\ne0$ and $acw-1=-1$. Otherwise $ac=1$ modulo $p$ and $p\nmid H$ because $H\mid c$. Both $w$-forms equal the nonzero $w-1$. The $u$-forms vary or equal $-1$.
* If $p\mid y$, then $u=1+H/(a-b)$ with nonzero denominator. If $p\mid a$, then $p\nmid H$ and $c=0$ modulo $p$, so $u-1\ne0$ and $bcu-1=-1$. Otherwise $bc=1$ modulo $p$ and $p\nmid H$, so both $u$-forms equal the nonzero $u-1$. The $w$-forms vary or equal $-1$.

For $p\ge5$ the four forms exclude at most four parameters. At $p=3$ we have $3\mid c$, leaving at most two exclusions. At $p=2$ the pair $(u,w)=(0,0)$ solves the line by (2) and makes every form odd. This proves admissibility without a search for $c$.

**Equal factors.** If $a=b$, then $a=b=1$, $A=B$, $k=1$, and $H$ is positive and even. Put $u=t+H$, $w=t$ and use
$$
 (P_1,P_2,Q_1,Q_2)=(3u-1,2w-1,2u-1,3w-1).
$$
The difference of the two products before multiplying by $A$ is $u-w=H$ in the direction $Q_1Q_2-P_1P_2$. Both products after adding 1 to each form equal $6uw$. The forms are distinct since $H>0$. At 2 use $t=0$, at 3 only the two forms with slope 2 can vanish, and at larger primes there are at most four excluded residues. Thus (3) and admissibility also hold in this case.

**[UNVERIFIED GAP]** The exact additional assertion needed from prime distribution is that the constructed admissible quadruple has unbounded simultaneous prime parameters. No finite computation proves this. The necessity of (2), the polynomial identities and the local tests require no prime distribution conjecture.

## 3. A sharp count of moving prime factors in this setting

With (2) and large coprime cofactors $U,V$ as in §1, the equation becomes $A\sigma(U)=B\sigma(V)$. Subtracting $AU-BV=-h$ gives
$$
 h=A(\sigma(U)-U)-B(\sigma(V)-V). \tag{4}
$$
A prime has proper-divisor sum one. A composite $z$ has proper-divisor sum at least $1+\sqrt z$, using the quotient by its least prime factor. Consequently for all sufficiently large members, either both cofactors are prime or both are composite. In the first case $h=A-B$.

If $h=A-B>0$, put $U=bt-1$, $V=at-1$. These give $BV-AU=h$ and $A(U+1)=B(V+1)$, and are admissible because $t=0$ works at every prime. Two moving primes therefore suffice under Dickson's conjecture. If $h\ne A-B$, at least four prime factors counted with multiplicity are necessary across the two moving cofactors. Section 2 attains four under the same conjecture. Taking $A=1$ and any even $k$-perfect $B$ shows in particular that **every** $h$ coprime to $B$ has a four-prime construction, with no upper limit on $h$.

## 4. Exact checks and examples

[regular.py](regular.py) checks integrality, positive slopes, primitivity, admissibility and both degree-two polynomial identities for 42,755 compatible triples $A,B\le50$, $h\le64$, independently of the abundancy condition. It also checks the abundancy identity for a library of 85,650 candidate pairs and produces [explicit polynomials](regular.csv) covering 189 of the 384 cells $1\le h\le64$, $1\le k\le6$. The original coefficient search found 186. This is coverage of the construction, with no negative conclusion for uncovered cells.

[certify.py](certify.py) checks all 1,146 distinct solutions of the original search, rebuilding both sides from their prime factors. It calls the [proof-based FLINT primality test](https://flintlib.org/doc/fmpz/fmpz_is_prime.html), including on the 746 distinct moving primes at least $2^{64}$. [certify.log](certify.log) records the results. [prime_examples.py](prime_examples.py) supplies solutions at all three extra cells $(7,1),(16,3),(64,3)$, as well as $(21,1)$ and $(2,3)$. The examples use smaller values of $c$ when the local tests pass and need no unproved assumption. Run the last two scripts with Python and python-flint 0.9.0. [The original search report](sonnet/REPORT.md) explains the independent segmented sieve, which covered $n\le3,999,999,000$ and $1\le h\le64$.

Two short exact checks are
$$
 \sigma(14\,182\,439\,040)=70\,912\,195\,200=5\sigma(14\,182\,439\,039)
$$
and, at $h=2,k=3$,
$$
 \begin{aligned}
 n&=4\,130\,839\,355\,697\,407\,041\,369\,349\,758
 =2\cdot257401928281155839\cdot8024103361,\\
 n+2&=8910720\cdot9628923673\cdot48144620171 .
 \end{aligned}
$$
The latter uses the supplied factor $8910720$ with a separate parametrization, at $t=360$ in [prime_examples.log](prime_examples.log). It gives $\sigma(n+2)=3\sigma(n)$.


## 5. Independent expanded checks

[extend.py](extend.py) reuses fixed factors across all compatible shifts, including pairs suggested by the smooth integer programs. [families.csv](families.csv) gives one admissible quadruple, a parameter and an explicit example for each of 247 pairs. In particular it covers every shift from 1 to 64 at multiplier 2. Each pair of columns with suffixes `_m` and `_c` specifies the form $mt+c$. [verify_families.py](verify_families.py) needs only this CSV and Python with python-flint. It compares coefficients of both quadratic identities, checks the local conditions, proves primality and reconstructs each divisor sum. [Its log](verify_families.log) records 860 distinct moving primes. The [additional multiperfect certificates](multiperfect/proof.md) use a separate verifier.
