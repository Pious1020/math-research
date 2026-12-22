# A single six-vertex obstruction in arity three

**Result.** Of the 1,512 isomorphism types of ternary hypertournaments on six vertices, one gives a bounded avoidance class. Of the remaining 1,511 types, exactly the 263 pair-cancelling types give amalgamation. Each of the other 1,248 types has a concrete failure of ordinary amalgamation over a base of size at most 17.

This treats one forbidden type. [The packing argument](../quaternary/proof.md) treats arbitrary single prohibitions on at least 13 vertices and certain families, including families of mixed sizes. [The array argument](large.md) gives smaller witnesses for sufficiently large prohibitions. For the general classification problem see [Konečný, Conjecture 1.4 and §6.2](https://arxiv.org/pdf/2611.20784). The earlier [sparse Ramsey construction](../proof.md) also works in higher arity.

## Definitions and the positive direction

An orientation is a function $\omega$ on ordered triples of distinct vertices with values in $\{0,1\}$. Odd permutations of the arguments toggle its value. The class $\operatorname{Forb}(\mathcal F)$ consists of all finite such structures containing no induced member of $\mathcal F$ up to isomorphism. A pair $x,y$ is flat if $\omega(x,y,z)$ is constant as $z$ ranges over the remaining vertices. Pair-cancelling means there is no flat pair, for structures of size at least four.

Call an orientation linear if in some order all its increasing triples are zero. Reversing that order gives all ones. Every size has just one linear isomorphism type. If a prohibited type is linear, the finite two-colour Ramsey theorem for triples bounds the size of every allowed structure. Otherwise all linear structures are allowed.

Amalgamation requires that any two members with a common induced base embed in an allowed structure with the embeddings agreeing on the base. For a family of pair-cancelling prohibitions this holds even with disjoint new vertices. First consider two one-point extensions by $a,b$ of the same base. Set every $\omega(a,b,z)=0$ on the base. A new forbidden copy would contain $a,b$ and hence have a flat pair. For general finite extensions, add the new vertices of the first side successively. At each step extend the enlarged first side by vertices of the second side one at a time, using the one-point construction over the previous first side together with the already processed second-side vertices. All prescribed relations and distinctness are preserved.

## How a diagram forces failure

Let a prohibited $F$ have size $t=m+2$ and a flat pair. List it as $a,b,1,\ldots,m$ with $\omega(a,b,i)=0$. A second listing has $\omega(a,b,i)=1$, for example by exchanging the first two vertices. Use an $m$ by $m$ array of base vertices. Make two extensions by $a$ and $b$, with the following prescriptions.

* The structure on every transversal, with either extension point separately, is the restriction of the first listing in row order.
* The structure on each row, with either extension point separately, is the restriction of the second listing in column order. The choice of the second listing may vary by row.

These prescriptions agree. The triples of base vertices with exactly two in one row and one outside it remain free. A diagram may also include an extra base vertex. There are two obligations. Each side must avoid all the prohibitions, and the links of $a,b$ on the base must differ on at least one pair. The second obligation prevents identifying $a$ with $b$ even under ordinary amalgamation.

Now any amalgam would colour every array vertex $z$ by $\omega(a,b,z)$. If every row has a zero, choose one zero per row. These vertices with $a,b$ give the first listing of $F$. Otherwise there is an entire row of ones, giving the second listing. This exhausts all completions.

## The six-vertex certificate

Only [diagrams.txt](diagrams.txt) and [verify.cpp](verify.cpp) are needed. The [verification log](verify.log) is short. Run in this directory with a C++17 compiler.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra -pedantic verify.cpp -o /tmp/ternary-check
/tmp/ternary-check diagrams.txt
~~~

Enumerate increasing triples in lexicographic order, storing the first bit at the low end of an integer. A type is the smallest integer obtained by all $6!$ relabellings, using the odd-permutation sign on each triple. The checker fills the orbit table on all $2^{20}$ orientations from scratch. It tests flatness by counting the four bits on each pair and skips only the linear orbit and the pair-cancelling orbits.

Each record gives the decimal type, base size $v$, then three hexadecimal tables. These are the base triples and the two extension links on pairs in lexicographic order, with the extension point first. The first sixteen base points have row-major order on a four by four array. The checker requires exactly one record per required orbit in order. For each record it verifies the following.

1. The two extension tables are different.
2. Every six-set containing at most one extension point avoids the indicated orbit. This checks $\binom v6+2\binom v5$ sets.
3. Each of the $4^4$ transversals gives the indicated orbit when its four colours are zero. Each of the four rows gives that orbit when its four colours are one.

Step 3 checks the required copies directly, so neither a specific listing of $F$ nor the search algorithm has to be trusted. The 1,241 diagrams of base size 16 and seven of size 17 require 20,952,568 side exclusions and 324,480 forced-copy checks in all. All passed.

For discovery, [blowup.cpp](blowup.cpp) tried one common tournament for mixed triples, yielding 1,226 diagrams. [search.py](search.py) completed the other 22 using a Boolean solver. [make_data.py](make_data.py) expanded the results. Neither the solver nor any of its negative answers are used in verification.

