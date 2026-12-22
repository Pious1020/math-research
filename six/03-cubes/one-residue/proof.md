# Long sequences with few disjoint zero-sums and an exact cube threshold

Write $C_m=\mathbb Z/m\mathbb Z$, $m\ge2$. A sequence is indexed, so repeated entries count separately. A zero-sum is a **nonempty** set of positions with sum zero. We use the following theorem of [Savchev and Chen](https://arxiv.org/abs/math/0602568). A zero-sum-free sequence of length greater than $m/2$ in $C_m$ can be written $c_i g$ with $g$ a generator, $1\le c_i<m$ and $\sum c_i<m$.

We first prove a version for several disjoint zero-sums. We then determine the longest projective cube in the complement of a subgroup with one element added back. Together with one two-element case this gives counterexamples to [Meng, Conjecture 2](https://arxiv.org/abs/2311.12318v2) in dimension five and every dimension at least seven. No exhaustive search is needed for the proofs.

## 1. A packing theorem

**Theorem 1.** Fix $k\ge2$. A sequence of length $h>(k-1)m$ in $C_m$ has no $k$ pairwise disjoint zero-sums if and only if
$$
 x_i=c_i g,\quad g\text{ a generator},\quad 1\le c_i<m,\quad \sum_i c_i<km. \tag{1}
$$
When it exists, this choice of $g$ is unique. The number of such ordered sequences is $\varphi(m)\binom{km-1}{h}$.

**An elementary integer lemma.** A list of $a$ positive integers of sum $a+e$, with $0\le e<a$, represents every integer from 0 to $a+e$ as a subset sum. Indeed any term $b$ has at least $a-e+b-2\ge b-1$ ones elsewhere if $b\ge2$. Starting with the ones, each next term extends the interval of sums with no gap.

If moreover $e\le j$, all targets in this interval at most $j+e$ have a representation using at most $j$ terms. Take a shortest representation. If it uses at least $j+1$ terms, an omitted term $b\ge2$ would leave at least $j+1-(e-b+1)\ge b$ selected ones. Replacing $b$ ones by that term shortens the representation. Thus every nonunit term is selected and the sum is at least $j+1+e$, a contradiction. Here and below a one means a coefficient equal to 1.

**Proof of (1).** Sufficiency follows since each zero-sum consumes integer weight at least $m$. For necessity, every $m$ terms contain a zero-sum by the $m+1$ partial sums starting at zero. Consequently $h<km$ and there is no zero entry, since deleting one would leave at least $(k-1)m$ terms. Let $C$ be a shortest zero-sum and $r=|C|$, so $2\le r\le m$. For $m=2$ all terms equal the unique generator and the conclusion is immediate. Assume $m\ge3$.

Induct on $k$, using the quoted theorem for a zero-sum-free list of length greater than $m/2$.

First suppose $k\ge3$ or $k=2$ and $r\le\lceil m/2\rceil$. The complementary list $B$ of length $a=h-r$ has no $k-1$ disjoint zero-sums. For $k\ge3$ its length exceeds $(k-2)m$, so induction applies. For $k=2$ it is zero-sum-free and $h-r>m/2$. In both cases choose a generator putting $B$ into positive coefficients of sum $a+e<(k-1)m$. Thus
$$
 0\le e\le r-2,\qquad e<a.
$$
The last inequality follows from $a\ge m+1-r\ge r-1$ when $k=2$ in this case, and $a>m$ when $k\ge3$.

For any coefficient $c$ in $C$ we must have
$$
 c\le m-r+1-e. \tag{2}
$$
Otherwise $m-c\le r-2+e\le a+e$. Apply the integer lemma to $B$ with $j=r-2$ to form a shorter zero-sum together with $c$. In particular $B$ has at least $a-e\ge m-r+1-e$ ones.

The integer sum of $C$ is a positive multiple of $m$. If it were at least $2m$, stop at the first prefix of weight at least $m$. Its weight is $m+t$, $0\le t<c$, where $c$ is its last term. Use the prefix **before** $c$ with $c-t$ ones of $B$, and the suffix **after** $c$ with another $t$ ones of $B$. These are two disjoint zero-sums. Both are nonempty, since $c<m$ and the prefix cannot have exhausted $C$. There are enough ones by (2). The unused terms of $B$ number at least
$$
 h-r-c\ge (k-2)m,
$$
again by (2), so give $k-2$ more disjoint zero-sums. This contradiction gives weight exactly $m$ for $C$, as desired.

The remaining case is $k=2$, $r>\lceil m/2\rceil$. Choose a zero-sum-free sublist $D$ of length $a=r-1$ when $r-1>m/2$. Otherwise $m$ is even and $r=m/2+1$. In this case choose $a=r$. If every sublist of size $r$ had a zero-sum it would itself sum to zero by minimality. Exchanging one position forces all entries equal, which makes their order $r$, impossible because $m/2<r<m$. In either case $a\ge r-1$, $a>m/2$, and a zero-sum-free $D$ exists. Normalize $D$ by Savchev–Chen. Its excess $e$ satisfies $e\le m-1-a\le m-r\le r-2$.

With this choice of $a$, (2) holds for every outside $c$ because $r-2\le a$. Replace any one in the list by that outside $c\ge2$. The new excess is $e+c-1\le m-r\le r-2<a$. Hence the integer lemma still applies, without requiring the modified list to be zero-sum-free. At each step apply the argument for (2) again to the current list with its new excess. There is always a one to replace since the excess is strictly less than the length. After finitely many steps all nonones lie in the list. The excess $E$ of the entire sequence is at most $m-r$ if any replacement occurred, and if none occurred it is at most $m-1-a\le m-r$. The total of the nonones is at most $2E<m$. If the total weight were at least $2m$, take all nonones and enough ones for weight $m$, and another $m$ ones. That would give two disjoint zero-sums. This completes the proof of (1).

## 2. Rigidity of the lifts

The following observation proves uniqueness and controls lifts to a bigger group. Let the coefficients be as in (1), and let $b_i$ lie in any abelian group. Suppose every subset of coefficient sum **exactly $m$** has the same sum of $b_i$. Then
$$b_i=c_i b\quad\text{for a single }b. \tag{3}$$

Indeed the excess $E=\sum c_i-h\le m-2$. There are at least $h-E\ge (k-2)m+3$ ones. They all have the same label $b$ because after deleting two ones the remaining list has length $h-2\ge m-1$ and excess $E\le m-2$. The integer lemma supplies a subset of weight $m-1$ to which we can add either one. For a term $c\ge2$ there are at least $h-E+c-2\ge c+1$ ones. Remove this term and $c$ ones. What remains has length $h-c-1\ge m-c$ and excess $E-(c-1)\le m-c-1$. Use the integer lemma for weight $m-c$ and compare the two completions. This proves (3).

If a second normalization exists, every weight-$m$ subset for the first has weight $m$ for the second as well. In fact the subset uses at most $m$ positions and the rest supply $k-2$ further disjoint zero-sums. A weight of at least $2m$ for the subset in the second normalization would contradict its total weight bound. Apply (3) to the second coefficients, as integers, to get $b_i=c_i b$. There exists a weight-$m$ subset by the integer lemma. It gives $mb=m$ and hence $b=1$. This proves uniqueness. For a fixed generator the positive lists with total at most $km-1$ are counted by $\binom{km-1}h$, by their strictly increasing partial sums. Every entry is below $m$ by $h>(k-1)m$. This proves the count.

The restriction to nonzero coefficients fails at equality for every $k,m$. Indeed $0,1^{(k-1)m-1}$ has at most $k-1$ disjoint zero-sums. The [exact boundary classification](../boundary/proof.md) treats zero as a coefficient of weight $m$ and also resolves the remaining exceptions. Even excluding zeros, at $k=2$, $m=2s\ge6$, take $m-3$ ones and three copies of $s+1$. A zero-sum cannot use zero or two copies of $s+1$, and one copy requires $s-1$ ones. Two such blocks would require $m-2$ ones. A block using all three copies leaves too few ones for a second block. Yet the displayed sum is $5s$, and multiplication by any other unit makes the ones contribute at least $3(m-3)$ and the three remaining terms at least three, already $\ge2m$.

## 3. Exact cube height for one additional residue

Let $m,\ell\ge2$, $1\le e<\ell$, $N=m\ell$ and
$$
 A=(C_N\setminus mC_N)\cup\{me\}.
$$
A projective $d$-cube consists of the sums over all nonempty index subsets of a list of length $d$.

**Theorem 2.** The maximum dimension of a projective cube contained in $A$ is
$$
 \begin{cases}
  2m-1,&\gcd(m,\ell,e)=1,\\
  m,&\gcd(m,\ell,e)>1.
 \end{cases} \tag{4}
$$
Moreover every witness of length $d>m$ is $c_i b$ with $\gcd(b,m)=1$, $b\equiv e\pmod\ell$, $c_i\ge1$ and $\sum c_i<2m$.

Reduce the generators modulo $m$. Two disjoint zero-sums would each lift to $me$, while their union would have to lift to both $me$ and $2me$, which are unequal. For $d>m$, apply Theorem 1 with $k=2$, then (3) to the original generators in $C_N$. Every weight-$m$ subset has sum $me$, so $mb=me$ in $C_N$, or $b\equiv e\pmod\ell$. Its reduction is the chosen generator, because there is a coefficient one. Such a $b$ exists precisely when $\gcd(m,\ell,e)=1$. For sufficiency impose $b\equiv1$ at every prime dividing $m$ but not $\ell$, along with the congruence modulo $\ell$. The Chinese remainder theorem applies.

Conversely any such list works, since the only positive multiple of $m$ it can realize as a coefficient sum is $m$. In particular $2m-1$ copies of $b$ work. Regardless of the gcd, a list of length $m$ is given by $m-1$ copies of 1 and $1+m(e-1)$. The only zero-sum modulo $m$ is the full list. This proves (4).

## 4. One extra case with two allowed residues

In $C_{36}$ take all residues outside $6C_{36}$ together with $12,18$. The cube height is **seven**. A list of five ones and two sevens works, as its only sums divisible by six are 12 and 18.

Suppose eight generators worked. Modulo six they have no two disjoint zero-sums since the sum of any two of $12,18$ lies outside the allowed set. Apply Theorem 1 with $m=6,k=2$. We obtain eight coefficients with sum at most 11, at least five ones, and a common generator $g$ of $C_6$.

We first show that the original labels of all the ones agree. If two differ, remove them. Every weight-five subset of the remaining six positions can be completed with either removed one. The two sums in $C_{36}$ must be 12 and 18 in some order. This order is fixed by the nonzero difference of the two removed labels, since $6\ne-6$ modulo 36. Thus the weight-five subsets all have identical label sum. The remaining six coefficients have excess at most three. Comparing two ones using a weight-four subset of the other four, and comparing a coefficient $c\ge2$ against $c$ ones using weight $5-c$ of the other $5-c$ positions, proves proportionality as in (3). In the second comparison there are at least $6-3+c-2=c+1$ ones, and the remaining excess is at most $4-c$. The six positions also have a weight-six subset by the integer lemma. Its sum would be $6b$ with $b\bmod6=g$, impossible since neither 2 nor 3 generates $C_6$.

Now if there are six ones, their common label gives the same contradiction. Otherwise there are five ones and exactly three twos. Write the common label of the ones as $b$, and those of the twos as $2b+6u_j$ for $u_j\in C_6$. Any nonempty selection of twos can be completed by ones to weight six. Consequently all nonempty sums of the three $u_j$ lie in the two-element set $\{2-b,3-b\}$ modulo six. This set excludes zero. The three successive nonempty partial sums would therefore be distinct and nonzero, a contradiction.

## 5. The counterexamples

For odd $d\ge5$, put $m=d-1$. For even $d\ge10$, put $m=d-2$. In both cases $m$ is even, and (4) at $\ell=4,e=2$ gives a cube of maximum dimension $m<d$ and density
$$
 1-\frac{3}{4m}>1-\frac1d
$$
because $3d<4m$. At $d=8$ use §4, with density $32/36>7/8$. Pull back under reduction to every multiple of $\operatorname{lcm}(d,4m)$, or $\operatorname{lcm}(8,36)=72$ at eight. Every indexed sum is preserved and density is unchanged. This is the claimed infinite family. The argument does not settle $d=6$.

The complementary [finite-input proof](../proof.md) uses only elementary arithmetic and the five checked small inputs. Here [packings.py](packings.py) and [scan.py](scan.py) provide independent regression tests for the unbounded arguments.
