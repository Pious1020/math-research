# A linear range for the sharp orientation formula

**Theorem.** If $d\ge5$ and $n\ge 7d+484$, then
$$
 \boxed{\displaystyle m(n,d)=\binom{n-d}{2}+n+2.}
$$
Here $m(n,d)$ is the least size guaranteeing a diameter-at-most-$d$ orientation in each connected bridgeless simple graph of order $n$. In particular the [proposed formula](https://arxiv.org/pdf/2508.17569#page=2) holds throughout $5\le d\le(n-484)/7$. The lower bound is [Boriboon–Kittipassorn, Theorem 3(i)](https://arxiv.org/pdf/2508.17569#page=2).

The proof uses the [finite rooted lemma and its verification](proof.md#3-the-finite-rooted-lemma) from the earlier quadratic bound. In particular, the positive witnesses for the exceptional forms are all on at most **nine** vertices, checked explicitly by [verify.py](verify.py). We give the rest of the proof here so that the dependence on $n,d$ can be checked separately.

Our additional input is Surmacs's bound $7a/(\delta+1)$ for the oriented diameter of a connected bridgeless graph with $a$ vertices and minimum degree $\delta$, as stated in [Cochran, Large Girth and Small Oriented Diameter Graphs](https://arxiv.org/abs/2201.07618). For diameter two we use the [size theorem of Cochran, Czabarka, Dankelmann and Székely](https://arxiv.org/abs/1808.08996).

## 1. An induction step that saves vertices

Write $F(n,d)=\binom{n-d}{2}+n+2$. Induct on $d$, with upper bound $F$ available for $d=2$, [three](../induction/proof.md) and [four](../four/large.md) at the orders used below. The diameter-four input starts at $n=512=7\cdot4+484$. For $d\ge5$ assume $n\ge7d+484$ and $|E(G)|\ge F(n,d)$. Suppressing a degree-two vertex with nonadjacent neighbors reduces $n,d$ by one and costs one edge, as proved in [§1 of the quadratic argument](proof.md#1-reduction-to-a-dense-core). Thus we can assume every degree-two vertex lies in a triangle.

Partition the vertices into a connected bridgeless induced core $H$ on $M=n-t$ vertices and a set $L$ of $t$ others. Let $z$ count edges meeting $L$. Contract $H$ to $0$, delete loops, and use the root notation of the [finite lemma](proof.md#3-the-finite-rooted-lemma). The simple graph $S$ has order $m=t+1$, and $B$ denotes the vertices with multiple contacts in $H$. A strong orientation of the contracted multigraph can always be chosen using both directions at each multiple edge. The hypotheses of the finite lemma hold for every such partition by the triangle condition and bridgelessness. In the original graph, a directed path in the quotient needs at most one additional passage through $H$.

Suppose the quotient admits directed diameter at most $q=t-r$, where
$$
 1\le r\le t/2,\qquad z\le t+r\left(n-d-\frac{r+1}{2}\right). \tag{1}
$$
Then $H$ has at least $F(n-t,d-q)$ edges, since the right side in (1) is exactly $F(n,d)-F(n-t,d-q)$. Necessarily $d-q\ge2$, since otherwise this would exceed $\binom{n-t}2$. Also $n-t\ge7(d-q)+484$ since $t\le2q$. Apply induction to $H$ and lift the two orientations. This settles $G$.

## 2. Choosing the partition

Initially let $L$ consist of the vertices with degree below $n/4$. There are fewer than $8d/5$ such vertices. Indeed any $j=\lceil8d/5\rceil$ would account for more than
$$ j(3n/4-(j+1)/2)>dn $$
missing edges, whereas the entire graph has at most
$$ (d-1)n-d(d+1)/2-2. \tag{2}$$
Here $(j+1)/2\le4d/5+1<n/8$. The initial core has minimum degree at least $n/4-t$. It is connected and bridgeless. If a cut had at most one edge, each side would have size at least $n/4-t$, using the degree of any vertex on it. Missing edges across this cut and at the $t$ removed vertices would total at least
$$
 (n/4-t)(3n/4)-1+t(3n/4-(t+1)/2)
 =3n^2/16-t(t+1)/2-1>dn .
$$
The last inequality uses $t<8n/35$, $n\ge512$ and $d<n/7$.

While $z>n-d+t-1$ and some vertex in $L$ has at least two contacts in $H$, transfer one such vertex to $H$. This preserves connectedness and bridgelessness, since the new incident edges lie on cycles. It decreases $z$ by the number of contacts of that vertex, less than $n/4$.

**If $z>n-d+t-1$ at termination**, the quotient is simple, with exactly $z$ edges. We show that it saves enough steps to apply (1). First, $t<9d/8$. Indeed at most $t$ edges join $L$ to the core, giving at least $t(n-t-1)$ missing edges. This function increases up to $8d/5$, and its value at $9d/8$ exceeds (2) already for $n\ge7d$. Consequently the density parameter $k=z/t$ satisfies
$$ k>1+(n-d-1)/t>19/3,\qquad k\le (t+1)/2. $$

Among all subgraphs of the quotient on at least two vertices choose $J$ maximizing $|E(J)|/(a-1)$, where $a=|V(J)|$. Its ratio is at least $k$. It is connected, and a bridge is impossible, since its ratio would be a weighted average of the ratios of the two sides and the value 1 for the bridge. Singleton sides have weight zero. Vertex deletion gives $\delta(J)\ge k$ and simplicity gives $a\ge2k$.

We claim $J$ has an orientation of diameter at most $a-1-r$, for $r=\lceil k/4\rceil$.

* For $k>7$, $\delta(J)\ge8$. Surmacs's bound saves at least $2a/9-1\ge4k/9-1>k/4$ compared with $a-1$. The saving is an integer.
* For $19/3<k\le7$, $r=2$ and $\delta(J)\ge7$. For $a\ge17$ the same bound saves at least $a/8-1>1$. For $13\le a\le16$, $|E(J)|>(19/3)(a-1)\ge\binom{a-2}2+4$, so the diameter-three theorem applies. These are all possible orders.

Contract $J$ and strongly orient the resulting bridgeless multigraph, whose directed diameter is at most $t+1-a$. Lifting gives diameter at most $t-r$ on the quotient. Since $t\ge12$ and $k\le(t+1)/2$, we have $r\le t/2$. Moreover
$$ z=kt\le4rt< (9/2)rd\le r(n-d-(r+1)/2). $$
This proves (1) and finishes this branch.

**If $z\le n-d+t-1$ at termination**, one saved step suffices in (1) for $t\ge2$. So for $m\ge4$ we only need to consider the seven exceptional rows of the finite lemma, and in particular $t\le8$. For these rows $|B|\le2$ and $|E(S)|\le m+2$. Every vertex in $L$ had degree below $n/4$ originally. Thus
$$ z\le m+2+\sum_{v\in B}(k_v-1)\le m+n/2,\tag{3}$$
where $k_v$ is the number of contacts of $v$. For $t\le2$, (3) holds directly. In all these cases there was **no transfer**. Otherwise the last transfer started with $z>n-d+t$ at the preceding size $t+1$ and ended with $z>3n/4-d+t>m+n/2$. Hence
$$
 t\le8,\quad \delta(H)\ge n/4-t,\quad t\le d-1.
 \tag{4}
$$
The last inequality follows from $z\le n-d+t-1$ if $t=d$, and more generally from (3). For $t\ge d$ the lower edge bound forces $z\ge n+2$, contradicting (3).

## 3. The remaining cores

Let $b$ be the number of missing edges of $H$. We use (3) and (4) throughout.

**If $t\le d-4$**, core diameter four suffices. For $d\ge38$ even a core diameter of 30 suffices, and Surmacs gives $7n/(n/4-7)<30$. For $d\le37$, choose $h$ in $H$ with at most $2dn/(n-8)<2.1d$ nonneighbors by averaging. Each $N_H(h)\cap N_H[v]$, $v\ne h$, has at least $n/4-8-2.1d$ vertices. The hub coloring argument of [§2](proof.md#2-core-distances) applies since $n2^{1-n/4+8+2.1d}<1$.

**If $t=d-3$**, $b\le2M-7+z-m<5n/2$. We need diameter three on the core. Orient its edges independently and fairly. For two endpoints with $c\ge n/10$ common neighbors use the $c$ edge-disjoint two-step paths. Otherwise use both these paths and three-step paths through a matching between the two exclusive neighbor sets. Each exclusive set has size at least $n/4-9-c>A=3n/20-9>0.13n$. The cyclic shift matching argument gives at least $n/4-9-c-b/A>n/4-29-c$ matching edges. All the paths are edge-disjoint, so the total failure probability is bounded by
$$ n^2\big((3/4)^{n/10}+(7/8)^{n/4-29}\big)<1. $$
The lifted diameter is at most $t+3=d$.

**If $t=d-2$**, $b\le M-4+z-m<3n/2$. Use the same definition of a poor pair as in the [diameter-four proof](../four/large.md), namely fewer than $n/10$ common neighbors. At most six vertices occur in poor pairs. Otherwise choose a poor pair and five further endpoints. These give more than
$$ M-2-n/10+5(3n/20-9)-21\ge1.65n-76>3n/2 $$
missing edges. Each poor pair has at least $A-b/A>3n/20-21$ edge-disjoint three-step paths by exclusive-set matching. Even with four prescribed arcs we can achieve diameter three and both distances at most two for all nonpoor pairs, since
$$ n^2(3/4)^{n/10-4}+36(7/8)^{3n/20-25}<1 . $$

A multiple vertex with at least eight contacts can choose both outside the poor endpoints. Every request in its row involves it. Otherwise $z-m\le2+2\cdot6$ and $b\le M+10$. Two disjoint poor pairs give more than $2(M-2-n/10)-4$ missing edges, too many. Two poor pairs sharing a vertex of core degree $D$ give more than
$$ M-1-D+2(D-1-n/10)-1\ge M+n/20-12>M+10 . $$
Thus at most one poor pair remains. The contact selections and prescriptions of [§4, starting with the case $b\le M-3$](proof.md#4-when-there-are-d-2-low-vertices) apply word for word. They use only $b\le M-4+z-m$, the single poor pair, and the ability to prescribe four arcs. This shortens every requested core passage to at most two steps.

**If $t=d-1$**, $b\le z-m-2\le n/2-2$. Every pair has at least $M-2-b\ge n/2-8$ common neighbors. Thus one can attain core diameter two with any four prescribed directions. Apply the [one-step request argument of §5](proof.md#5-when-there-are-d-1-low-vertices). In its last two cases T5 and T6 the separate core argument needs many common neighbors outside a set $P$. Here $k<n/4$, $|P|\le k$ and $b\le k-2$, giving at least $M-|P|-2-b\ge n/2-8$ such neighbors. This suffices for exactly the same probability estimate.

Both displayed probability bounds are below one at 512, even rounding each exponent down. They decrease thereafter, since $(513/512)^{20}(3/4)<1$ and $(513/512)^8(7/8)<1$. See [linear_bounds.py](linear_bounds.py). This completes the induction.

The [verification instructions](proof.md#verification-and-scope) for the finite lemma are unchanged. The theorem does not cover all $d+2\le n<7d+484$ or the remaining small orders at diameter four.
