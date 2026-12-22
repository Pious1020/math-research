# The exact length boundary for packing zero-sums in a cyclic group

Let $m,k\ge2$, $h=(k-1)m$ and $S$ be an indexed list of length $h$ in $C_m$. Write $\nu(S)$ for the maximum number of disjoint nonempty zero-sums. Write $[x]_g$ for the coefficient of $x$ in a generator $g$, taken in $1,\ldots,m$ (so zero has cost $m$), and $w_g(S)=\sum_{x\in S}[x]_g$. Call $S$ normal if some $w_g(S)<km$. Exponents on entries below denote multiplicity.

## Classification

The lists with $\nu(S)<k$ are all normal lists and the following two disjoint exceptional families. Both require $k=2$ and $m=2s\ge6$. Form $T=S\,(-\sum S)$ by appending one position. Up to multiplication by a unit and permutation of positions the exceptions are precisely
$$
 \begin{array}{ll}
 {\rm I}& T=2^{\,2s-1}\,a\,b,\quad a,b\text{ distinct odd residues},\quad a+b=2\text{ in } C_{2s},\\[2pt]
 {\rm II}&T=1^{\,2s-j}\,(s+1)^j\,s,\quad j\text{ odd},\quad 3\le j\le 2s-3 .
 \end{array}
$$
One can delete any position of such a $T$ to recover an exceptional $S$. In each case a shortest zero-sum in $S$ has length $s$.

The number of **ordered** lists with $\nu(S)<k$ is
$$
 \varphi(m)\binom{km-1}{(k-1)m}+\Delta,
$$
where $\Delta=0$ for $k\ge3$ or $m=2$. For $k=2$, the other values are
$$
 \begin{array}{ll}
 m=3 &: -6,\\
 m\ge5\text{ odd} &: -\varphi(m)\binom{m+1}2,\\
 m=2s\ge4 &: (m+1)\varphi(s)
 \left[s(s-\gcd(s,2))+2^{2s-1}-4s\right].
 \end{array}
$$
This extends the [strict-length theorem](../one-residue/proof.md). The existence of a normalization for $k\ge3$ also follows directly by applying [Cziszter–Domokos, Lemma 7.3](https://arxiv.org/pdf/1205.3011#page=10) to $T$ with their parameter $k-1$. The two-block case needs a separate argument.

## 1. Reducing to a zero-sum list

A normal list cannot have $k$ disjoint zero-sums, since each costs at least $m$. For any $k$, $\nu(T)=\nu(S)+1$. Indeed a maximum packing in $S$ extends by using all remaining positions of $T$, including the appended one. Conversely at most one disjoint block meets the appended position. Furthermore
$$
 w_g(S)<km\quad\Longleftrightarrow\quad w_g(T)=km,
$$
because $|T|=(k-1)m+1$, the weight of $T$ is a multiple of $m$, and the last cost belongs to $[1,m]$.

Every $m$ terms contain a nonempty zero-sum by partial sums. In particular $\nu(T)\ge k$, and we need only consider $\nu(T)=k$. If a zero entry occurs, deleting it leaves a zero-sum list of length $(k-1)m$ with at most $k-1$ disjoint blocks. All minimal zero-sums in that list have length $m$, since a shorter one would leave more than $(k-2)m$ positions of sum zero. Every selection of $m$ positions must therefore itself sum to zero. If the list is longer than $m$, exchanges show all terms agree. A minimal zero-sum of length $m$ also consists of a repeated generator. In any order the first $m$ partial sums starting at the empty sum exhaust the group, and interchanging two adjacent terms changes only one of those partial sums, so the terms coincide. The common order must be $m$. This proves normality when a zero occurs.

For $k\ge3$ the cited lemma gives a generator, $(k-2)m$ copies of that generator and two lists of weight $m$ in $T$, as required. An alternative argument uses only the earlier strict-length theorem. Take a shortest zero-sum $C$ in $T$ of size $r$. We have $r<m$ since otherwise exchanges would make all entries equal, impossible for $|T|\equiv1\bmod m$ with no zero. Write $V=T\setminus C$. Remove one position from $V$. The rest has length $(k-1)m-r>(k-2)m$ and cannot have $k-1$ disjoint blocks, since the removed position would then lie in an additional zero-sum in $V$. The strict theorem and restoration of that position give $w_g(V)=(k-1)m$.

We use the elementary fact that a positive list of length $a$ and weight $a+e$, $e<a$, represents every integer from $0$ to $a+e$. For a nonone $b$ there are at least $a-e+b-2\ge b-1$ ones. Thus adjoining the nonones to the ones keeps the subset sums an interval. Here the excess of $V$ is $r-1$, and $|V|\ge m+2$. Each $c$ in $C$ expressed in $g$ satisfies $c\le m-r+1$, since otherwise $m-c\le r-2$ can be formed in $V$, contradicting shortest length. There are at least $(k-1)m+2-2r\ge m-r+1$ ones in $V$. If the weight of $C$ is at least $2m$, order it and stop at the first term $c$ that makes the running weight reach $m$. The part before it has weight $p<m$ with $p+c\ge m$. Complete this part with $m-p$ ones and the part after it with $p+c-m$ ones. Both resulting lists are nonempty zero-sums. The remainder has sum zero and at least $|V|-c+1\ge(k-2)m+1$ positions, including the removed $c$, hence at least $k-1$ additional blocks. This contradicts $\nu(T)=k$ and proves $w_g(C)=m$.

## 2. Two blocks when the longer one has weight $m$

Assume $k=2$, no zeros, and $\nu(T)=2$. Every proper nonempty zero-sum in $T$ is minimal, as it has a nonempty zero-sum complement. Call a minimal zero-sum an atom. Let $C$ be a shortest atom, $r=|C|\le (m+1)/2$ and $V=T\setminus C$. We first explain when we can choose this decomposition with $w_g(V)=m$.

* For $r<m/2$, delete any position of $V$. The remaining zero-sum-free list has length $m-r>m/2$. By [Savchev–Chen](https://arxiv.org/abs/math/0602568), it has weight below $m$ in some generator. Restoring the position gives weight $m$.
* For odd $m=2r-1$ suppose the minimum size is $r$. Some $r$ positions have nonzero sum, since otherwise all entries agree by exchanges and their order divides both $r$ and $m$. These positions are zero-sum-free, so in some generator their weight is $r+e\le m-1$ with $e\le r-2$. Any outside coefficient $c$ satisfies $c\le r-e$. Indeed if $m-c\le r-2+e$, it can be formed inside using at most $r-2$ terms. To verify this, take a shortest representation. If it uses at least $r-1$ terms, any omitted nonone $b$ leaves at most $e-b+1$ selected nonones and hence at least $b$ selected ones. Replacing them by $b$ shortens the representation. If all nonones are used, the weight is at least $r-1+e$, again impossible. This proves the bound by minimality of $r$. Replace a one in the selected positions by any outside nonone. The new excess is at most $r-1$. At equality the selected list has weight $m$ and we are done. Otherwise reapply the bound with the new excess. If there were no outside nonone before equality, $T$ would have weight at most $m+1+r-2<2m$, impossible. The excess increases at every step.
* For even $m=2r$ we handle separately in §3 a longer atom $V$ admitting no generator of weight $m$.

Take coordinates with $w(V)=m$, and let $t$ count the ones in $V$. Its excess is $e=r-1$ and $|V|=m+1-r>e$. For every coefficient $c$ of $C$ we claim
$$
 c\le t+1 .
$$
If $c>t$, represent $m-c$ in $V$ with the fewest possible terms. The representation has at least $e$ positions by minimality of $r$. Its complement has weight $c>t$, so omits from the representation at least one nonone $b$. At most $b-1$ ones are selected, or a shortening is possible. At most $e-b+1$ nonones are selected by excess. Equality must hold throughout. All selected nonones are twos and $b$ is the only omitted nonone, so the complement weighs exactly $t+1$. If $V$ contains no two, this also proves $V=1^{m-r}\,r$ whenever $c>t$.

Suppose $w(C)\ge2m$. In any ordering use the crossing term $c$ as in §1. If $c\le t$, the same two completions with ones leave a nonempty zero-sum remainder containing $c$, a contradiction. If $t=1$, then $|V|-e\le1$, $m=2r-1$, and $w(C)\le2r<2m$. Otherwise $t\ge2$. If $c=t+1$ and $V$ contains a two, use one two and $t-1$ ones. They can be divided in any two prescribed nonnegative weights summing to $c\ge3$, by placing the two in the larger part. The same contradiction follows.

Thus $V=1^{m-r}\,r$ and $C$ contains $c=m-r+1$. Any other term $x$ in $C$ with $2\le x\le r-1$ gives a shorter zero-sum with $c$ and $r-1-x$ ones. For $r\le x\le m-r$, begin the ordering with $c,x$. Now $x\le t$ is the crossing term, also impossible. It follows that $C=c^j\,1^{r-j}$, where $j\ge2$ and $m\mid (j-1)r$.

If $m=2r-1$ this divisibility is impossible. If $m>2r$, then $j\ge3$. When $m\ge3r-2$ use two copies of $c$, each with $r-1$ of the $m-r$ ones in $V$, leaving a nonempty zero-sum remainder. When $m\le3r-3$ use three copies of $c$ with $3r-3-m$ ones. These sum to $2m$ in only $3r-m<r$ positions. The only remaining case has $m=2r$ and $j$ odd, which gives family II.

## 3. The even case with an exceptional longer atom

Let $m=2s$ and $r=s$. An atom $V$ of length $s+1$ with no generator of weight $m$ cannot be split by replacing a term with two terms of the same sum while keeping an atom. Indeed such a longer atom has weight $m$ by deleting a term and applying Savchev–Chen. Merging the split pair would give the same weight for $V$.

For $m\ge12$ use [Savchev–Chen, Theorem 7.8](https://doi.org/10.1016/j.jnt.2017.01.001), also stated as [Theorem 1 in this open text](https://math.colgate.edu/~integers/w18/w18.pdf#page=2). Its range includes $s+1$ since $\lfloor 2s/3\rfloor+3\le s+1$. It gives
$$
 V=u^p v^q(v-zu),\quad p+q=s,\quad
 2v=(z+1)u,\quad 2p+(q-1)(z+1)+2=2s,
$$
where $p,q,z\ge1$, $u,v$ generate the group, and $q$ is odd exactly when $v\notin\langle u\rangle$. Hence $(q-1)(z-1)=0$. For $q=1$ the subgroup of $u$ has index two and $v-zu=u-v$. For $z=1$, $v=u+s$ by distinctness, and $u$ generates modulo $s$. A unit modulo $s$ lifts to a unit modulo $2s$. After scaling, the possibilities are
$$
 V=2^{s-1}a b,\quad a,b\text{ odd},\quad a+b=2,
 \qquad\text{or}\qquad
 V=1^p(s+1)^q\,s,\quad p,q\ge1,\quad p+q=s .
$$
In the latter formula one may interchange the projected lifts when choosing the coordinates. For $2s=4,6,8,10$, the short enumeration [verify.py](verify.py) checks the same alternatives by extending the subset sums of the first $s$ positions of every zero-sum multiset of size $s+1$. The numbers of exceptional atoms are $0,2,4,12$. Thus we can take $s\ge3$ here.

For $c\in C$, **every** representation of $c$ in $V$ has length at most two. Replacing that representation by $c$ yields a zero-sum of size at least $s$.

In the first alternative an even $c=2j$, $1\le j<s$, has the representation $a,b,2^{j-1}$ of size $j+1$, forcing $c=2$. If $a=b$, then $a$ is a generator with $2a=2$ and $V$ already has weight $m$. For an odd $c$, begin its representation with either $a$ or $b$, then add at most $s-1$ twos. Thus $c$ must be in $\{a,a+2\}\cap\{b,b+2\}$. This forces $\{a,b\}=\{s,s+2\}$ with $s$ odd and $c=s+2$. If no odd $c$ occurs we have family I. Otherwise the $2s$ terms of $T$ apart from one $s$ all reduce to $2$ modulo $s$, a generator there.

In the second alternative any residue $c$ equal to $j$ modulo $s$, $1\le j<s$, can be formed with $j$ of the $s$ lifted ones and the extra term $s$. Indeed both possible sums of the $j$ positions occur by exchanging opposite lifts. Thus $j=1$. The case $c=s$ gives a zero-sum pair with the $s$ in $V$, impossible. Once again $T$ has one $s$ and $2s$ terms with a common generating reduction.

After scaling, this gives $T=1^{2s-j}(s+1)^j s$ with $j$ odd by total sum. If $j=1$ the weight is $2m$. If $j=2s-1$ and $s$ is even, multiplication by $s+1$ reduces to $j=1$. When $j=2s-1$ and $s$ is odd, $s+1$ has order $s$ and the other two terms are distinct odd residues adding to $s+1$, yielding family I after scaling. The remaining choices give II.


## 4. Converse and count

In I a proper zero-sum must take either $s$ twos, or both odd residues and $s-1$ twos, by parity and the sum relation. In II it must take exactly $s$ lifted ones, with or without the additional $s$, by projection and the total sum. Thus three disjoint blocks cannot occur. After deleting any one entry, I still has $s$ twos, and II still realizes both lifts of a sum of $s$ projected ones by exchanging two different lifts. In either case a shortest block has size $s$.

For I any normalization of $T$ has weight at least $2(2s-1)+2=2m$. Equality would make the two distinct odds both one. For II let $x\in[1,s-1]$ represent the common reduction after scaling, and let $b$ count lifts with the larger coefficient. The weight is $2sx+sb+s$, and $b\ge3$. Thus both families are exceptional. They are disjoint by maximum multiplicity.

For a fixed generator, the positive coefficients of a normal $S$ are counted by the strictly increasing partial sums selected from $[1,km-1]$. The bound of $m$ per coefficient follows from the length. For $k\ge3$ the excess is at most $m-1$, so more than half the entries are ones, proving uniqueness.

For $k=2$, if two normalizations exist, each gives $T$ weight $2m$. Let $u\ne1$ be the unit relating them. If both $u$ and its inverse are at least three as positive representatives, each pair of coefficients adds to at least four. This contradicts total weight $4m$ on $m+1$ positions. Hence $m$ is odd and we may arrange $u=2$. Doubling costs and reducing to $[1,m]$ shows exactly two coefficients exceed $m/2$ (zero costs $m$ and is included in this rule). The weight forces precisely $1^{m-1}((m+1)/2)^2$. Conversely this pattern gives two normalizations. For $m\ge5$ there are exactly two, since a third would also require the more frequent value to have cost one or two. There are $\varphi(m)$ choices for the more frequent generator and $\binom{m+1}2$ ways to place the others. For $m=3$ the two possible generators give the same multiset $1^2 2^2$ with six arrangements. This gives the stated negative corrections.

Appending the last term is a bijection between ordered $S$ and ordered zero-sum $T$ of the prescribed sizes. For I the repeated term can be any of $\varphi(s)$ elements of order $s$. For each there are $(s-\gcd(2,s))/2$ unordered distinct odd pairs summing to it (remove the equal pairs), and $(m+1)m$ arrangements. For II choose the common reduction in $\varphi(s)$ ways and fix one generating lift of it. There are $m+1$ choices for the position of $s$, then $\sum_{j\ {\rm odd},\,3\le j\le m-3}\binom mj=2^{m-1}-2m$ choices. This also gives zero exceptions at $m=4$. For $m=2$ there is only one generator and the only obstruction to two blocks is having two zeros. These counts prove the formula.

## 5. Verification

Run the following in this directory with Python 3 and assertions enabled.

~~~sh
python3 verify.py
~~~

[The log](verify.log) includes an exhaustive packing check on 20 pairs of parameters, with zero entries allowed, and an exact comparison with all [previously enumerated lists](../sonnet-boundary/enum_k2.c) of exceptions at the eight saved moduli through 16. Only the small-atom enumeration in §3 is needed for the proof. The finite comparisons check the normalizations and counts independently of the proof. The unbounded result relies on the cited structural theorems and is not formalized in Lean.

