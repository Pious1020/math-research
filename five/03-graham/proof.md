# Graham's bound through 2,220,000,000,000

For every $2\le n\le2{,}220{,}000{,}000{,}000$, any $n$ distinct positive integers contain $a\ne b$ with $a/\gcd(a,b)\ge n$. This is sharp on $\{1,\ldots,n\}$. For $n=1$ it is true with $a=b$ and false if distinct indices are required. The order of the two indices is free. Requiring $i<j$ changes the statement and already fails on $\{1,2\}$.

[Balasubramanian and Soundararajan, Theorem 1.1 and §3](https://matwbn.icm.edu.pl/ksiazki/aa/aa75/aa7511.pdf) already cover this interval and the larger orders. The finite proof below uses the opposite-residue method with an independently generated prime cover, an elementary product-of-squares test, and a separate clique computation. It uses no analytic prime-gap estimate, and does not claim a new record.

## 1. Exact clique search

Put $H=n-1$. Assume every ordered ratio after reduction has numerator at most $H$, so its denominator is also at most $H$. Divide the inputs by the least one. Besides 1, every resulting rational has a unique reduced form $p/q$ with $1\le q<p\le H$. Join $p/q$ to $r/s$ when
$$\max(ps,qr)\le H\gcd(p,r)\gcd(q,s).$$
This is exactly the height test because $\gcd(ps,qr)=\gcd(p,r)\gcd(q,s)$ for the two primitive pairs, by considering each prime. A counterexample gives a clique of size $H$ in this graph. Conversely adjoining 1 to such a clique and clearing denominators gives a counterexample. The reduction imposes no upper bound on the original numbers.

[clique.py](clique.py) orders vertices by decreasing degree, greedily colors the candidate subgraph with independent color classes, then branches over vertices in reverse color order. The prefix ending at a given color uses at most that many colors, hence no larger clique. At each branch only earlier neighbors remain, so every clique is considered at its last vertex or excluded by a valid bound. This rules out $2\le n\le80$ in [python-clique.jsonl](python-clique.jsonl), including $1\le H<16$ needed below. The branch at $n=39$ exercises a nontrivial recursive call.

## 2. Residue pairs

Divide by the common gcd, which preserves every reduced quotient. Suppose $H\ge16$ and there are $H+1$ such integers. Let $p$ be an odd prime with $H<p<2H$ and put $g=2H-p$. No member is divisible by $p$, since one would then have reduced numerator at least $p$ against any member not divisible by $p$, and global gcd is one. Their residues modulo $p$ are distinct. If two agreed, cancelling the pair's gcd modulo $p$ would give distinct positive representatives at most $H<p$ in the same residue class.

The $p-1$ nonzero residues form $(p-1)/2$ pairs $\{z,-z\}$. At least $H+1-(p-1)/2$ of these contain two members. Dividing a corresponding pair by its gcd gives $a<b\le H$ with $a+b\equiv0\pmod p$, hence $a+b=p$ since $2H<2p$. There are just $H-(p-1)/2$ possible types, corresponding to $p-H\le a\le(p-1)/2$. Two different pairs therefore have the same type, say $(ad,bd)$ and $(ae,be)$ with $d\ne e$. We have $\gcd(a,b)=1$.

## 3. A repeated type forces a split square

Let $x/z$ and $y/w$ be the reduced forms of $ad/(be)$ and $ae/(bd)$. All four entries are positive and at most $H$. Multiplication gives
$$xy\,b^2=zw\,a^2.$$
Coprimality forces $a^2\mid xy$ and $b^2\mid zw$. Provided
$$2(p-H)^2>H^2,\tag{1}$$
we have $xy\le H^2<2a^2$ and likewise $zw<2b^2$. Thus $xy=a^2$ and $zw=b^2$.

If positive integers $u,v\le H$ satisfy $uv=t^2$ and $u<v$, write $u=t-j$, $v=t+k$ with $j,k\ge1$. Expansion gives $t(k-j)=jk$, so $k>j$ and $t\le jk<k^2\le(H-t)^2$. In particular, when
$$g^2\le p-H,\tag{2}$$
neither $t=a$ nor $t=b$ can split unequally. Therefore $x=y=a$ and $z=w=b$. Substitution in $x/z=ad/(be)$ gives $d=e$, a contradiction. This arithmetic step is verified in [GrahamPairs.lean](../lean/GrahamPairs.lean), including the cross-ratio reduction.

## 4. A prime obstruction for the remaining cases

Let $r$ be a prime with $H/2<r\le H$. Under our counterexample assumptions, no member can be divisible by $r$. Indeed there is a member not divisible by $r$ since the common gcd is one. Write the divisible members as $r x_i$ and the others as $y_j$. Then
$$ r x_i/\gcd(x_i,y_j)\le H<2r $$
forces $x_i\mid y_j$ for every $i,j$. In particular $r\nmid x_i$. Let $L=\operatorname{lcm}_i x_i$ and set $u_i=L/x_i$, $v_j=y_j/L$. Both lists have distinct entries within each list, none divisible by $r$. Moreover $u_i v_j=y_j/x_i\le H$. Write $U=\max u_i$, $V=\max v_j$. If both are at least two, there are at most $U+V\le UV\le H$ members. If either is one, its list has size one and the other list has at most $H-1$ entries (it omits $r$). Both alternatives contradict $H+1$ members.

## 5. Exact certificate and replay

[cover.cpp](cover.cpp) partitions $16\le H\le 2{,}219{,}999{,}999{,}999$ into 512 consecutive ranges with endpoints computed by integer division. At the next uncovered integer $L$, put $w=\lfloor\sqrt L\rfloor$. Search odd offsets $1\le h<w$ for a prime $p=2L-h$. On success use it through $R=\lfloor(p+w-1)/2\rfloor$, truncated at the end of the range. Store $h$ as an unsigned two-byte little-endian integer. A zero marks a single exception. The compressed stream [prime-cover.bin.gz](prime-cover.bin.gz) begins with an ASCII line containing the two endpoints and the number of ranges.

[verify.cpp](verify.cpp) independently decodes the partition, checks each endpoint, verifies every prime by trial division by a fresh sieve of all odd primes up to the square root, and rejects truncation or trailing data. The endpoint checks require $R<p<2L$, $(2R-p)^2\le p-R$ and $2(p-R)^2>R^2$ in integer arithmetic. The left side of (2) increases in $H$ while its right side decreases. The margin in (1) decreases. Thus all intermediate integers are covered. The prime divisor ceiling $2{,}110{,}000$ suffices since its square exceeds twice the upper endpoint. No probabilistic primality test is used.

The [independent log](verified.log) counts 5,960,845 prime records and only 20 exceptions in $H$,
$$18,26,29,33,48,60,61,62,63,74,95,105,111,153,165,270,677,678,679,680.$$
[holes.py](holes.py) takes the largest prime below $2H$ for each, verifies (1), and checks all 145 types by testing every integer $t<v\le H$ for $v\mid t^2$. The only split is $650^2=625\cdot676$, paired with $b=677$ at $p=1327$ for $H=677,678,679,680$. The prime 677 is forbidden by §4, so this type is impossible. See [exceptions.json](exceptions.json). This finishes the entire finite interval.

Run from this directory, with Python 3 and a C++20 compiler. The last command also reruns the small clique cases.

```sh
python3 clique.py --hi 80
c++ -std=c++20 -O3 -pthread verify.cpp -o verify
gzip -dc prime-cover.bin.gz | ./verify 6 > verified.log
python3 holes.py
```

To recreate the cover independently of the saved offsets, compile [cover.cpp](cover.cpp) with the same options and run `./cover 16 2219999999999 6 512 prime-cover.bin`. The third argument controls parallel workers.

## 6. Full Lean kernel proof

The theorem [GrahamProof.graham_finite](formal/Graham.lean) quantifies over every finite set of positive naturals of size $2\le n\le2{,}220{,}000{,}000{,}000$. The [axiom report](formal/final.log) lists only `propext`, `Classical.choice` and `Quot.sound`. There is also a self-contained, data-independent [Mathlib file](../lean/GrahamFinite.lean) through $2^{21}$ with the smaller certificates embedded as numeral literals.

The formal argument in [Criterion.lean](formal/Criterion.lean) allows $p=2H+1$ as well. The possible reduced first components then form the empty interval $[p-H,H]$. More generally, the nonzero residues and their negatives overlap in at least $2H+3-p$ places, so the $2H+1-p$ possible reduced first components cannot be distinct. This gives the two copies in §3 by counting ordered pairs. [Normalize](formal/Normalize.lean), [Residues](formal/Residues.lean) and [Pairs](formal/Pairs.lean) prove these reductions directly. [Forbidden](formal/Forbidden.lean) uses a chain of $H$ distinct ratios from §4. For $X=\max x_i$ and $Y=\max y_j$ take every $y_j/X$ followed by all $Y/x_i$ with $x_i<X$. The second group strictly exceeds $Y/X$ and all the ratios avoid $r$.

The arithmetic proof [Ticket.lean](formal/Ticket.lean) checks a second decomposition of the finite range. It handles $H=61,62$ and $677,678,679$ directly by bounding the two factors using $p=113$ and $1327$, respectively. On the three remaining half-open intervals $[1,61)$, $[63,677)$, $[680,2220000000000)$ it checks 5,960,832 candidate primes. The total differs from the C++ check because the lower intervals and the endpoints were repacked. A binary tree splits a proposed integer into 43-bit fields, verifies the right-end inequalities for each interval, and returns the product of its candidates, with zero signalling a failure. The theorem `scan_sound` proves coverage for arbitrary input. The check $\gcd(\mathrm{product},M)=1$ proves every candidate prime at once, since each is greater than one and at most $B^2$, and every integer $1,\ldots,B$ divides $M$. For the large blocks, $B=2{,}113{,}536$ and $M=B!$. [Factorial.lean](formal/Factorial.lean) proves divisibility using 129 products of 16,384 consecutive integers. The elaborators in [Numbers.lean](formal/Numbers.lean) only propose integers. Lean validates the conditions by kernel reduction, including the arithmetic on these integers.

For an entirely fresh build run `WORKERS=2 ./formal/replay.sh` from this directory. It starts from the compressed prime stream and sources, regenerates the data and all numerical Lean modules in an empty temporary directory, and checks the theorem and its axiom list. Set `LEAN_BIN` to the directory of a Lean 4.33.1 installation and `MATHLIB_PROJECT` to a Lake project with the pinned Mathlib version to override the local paths. The standalone proof can be checked separately from the parent directory with `./check-lean.sh lean/GrahamFinite.lean`.
