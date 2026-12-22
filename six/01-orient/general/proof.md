# The sharp size threshold for bounded-diameter orientations when $n\ge32d^2$

Let $m(n,d)$ be the least edge count forcing an orientation of diameter at most $d$ in every connected bridgeless simple graph of order $n$.

**Theorem.** For integers $d\ge5$ and $n\ge32d^2$,
$$
 \boxed{\displaystyle m(n,d)=\binom{n-d}{2}+n+2.}
$$

This proves [Boriboon and Kittipassorn, Conjecture 4](https://arxiv.org/pdf/2508.17569#page=2) in the indicated range. For diameters [three](../induction/proof.md) and [four](../four/large.md) the threshold in this large-order range is one smaller. This is a computer-assisted proof. A finite lemma below has an independent orientation checker, uses only Python's standard library, and involves graphs on at most ten vertices per component.

We use two results of [Boriboon and Kittipassorn](https://arxiv.org/pdf/2508.17569#page=2). Their Theorem 3(i) gives the lower bound. Their Theorem 2 states that a connected bridgeless simple graph of order $a\ge5$ with at least $a+3$ edges admits an orientation of diameter at most $a-2$. We also use the existence of a strong orientation in a bridgeless connected graph, which follows by directing a cycle and then successively adding directed ears.

## 1. Reduction to a dense core

Prove the upper bound by induction on $d$. For $d=4$ use the stronger [large-order result](../four/large.md), valid from $32\cdot4^2=512$. Suppose $G$ is connected and bridgeless and has at least
$$
 \binom{n-d+1}{2}+d+2=\binom{n-d}{2}+n+2
$$
edges. If a degree-two vertex has nonadjacent neighbors, suppress it and join its neighbors. The simple graph so obtained is connected and bridgeless, since cycles through the vertex shorten to cycles and every edge remains on a cycle. It has one fewer vertex and one fewer edge, enough for the induction at $(n-1,d-1)$. Subdividing the new arc increases any old distance by at most one. Paths starting at its head or ending at its tail need never use that arc, bounding the distances to and from the subdividing vertex as well. Assume henceforth that every degree-two vertex lies in a triangle.

Put $s=n/d\ge32d$. Call a vertex low if its degree is less than $s$, write $L$ for the set of low vertices, $t=|L|$, and put $H=G-L$, $M=n-t$. The total number of missing edges in $G$ is at most
$$ (d-1)n-d(d+1)/2-2. $$
Any $d$ low vertices would account for more than $d(n-1-s)-\binom d2=(d-1)n-d(d+1)/2$ missing edges. Thus $t\le d-1$.

Write $z$ for the number of edges meeting $L$ and $b$ for the number of missing edges in $H$. Then $z\le ts$ and
$$
 b\le\binom M2-\binom{n-d+1}2+z-d-2,\qquad \delta(H)\ge s-t.
 \tag{1}
$$
A neighbor in $H$ of a low vertex is called its contact.

Contract $H$ to a root $0$, deleting loops and retaining parallel edges. This connected multigraph has no bridge, since a single-edge cut would lift to one in $G$. Write $S$ for its underlying simple graph, of order $m=t+1$. Let $B$ be the low vertices with at least two contacts, and $k_v$ the number of contacts of each neighbor $v$ of the root. Thus
$$
 z=|E(S)|+\sum_{v\in B}(k_v-1).
$$
We use both directions on each root edge $0v$ with $v\in B$ and orient the other edges singly. A strong such orientation exists by starting with a strong orientation of the multigraph and adding any missing directions on those edges. The two directions are realized using distinct contacts. Extra edges always receive arbitrary orientations.

**Lifting rule.** If the core and the rooted graph have directed diameters $D$ and $a$, the lifted graph has diameter at most $D+a$. A shortest rooted path meets $0$ at most once. Replace it there by a path inside the core, possibly of length zero. When an endpoint lies in $H$, take it as the starting or ending vertex of this core path. If both endpoints are in $H$, the core alone suffices.

## 2. Core distances

If $t\le d-4$, it suffices that $H$ have an orientation of diameter four, since a strong rooted orientation has diameter at most $t$. Choose $h$ in $H$ with at most $3d$ nonneighbors there, possible by averaging since $b<dn$ and $2dn/M<3d$. Color its neighbors independently with two equally likely colors. For each $v\ne h$ in the core, $N_H(h)\cap N_H[v]$ has size at least $s-4d$. With probability of failure at most $n2^{1-s+4d}<1$, every such set sees both colors. For the resulting classes $A,C$ and the nonneighbors $R$ of $h$, orient all available edges along $h\to A\to C\to h$ and $A\to R\to C$. Every vertex is at distance at most two both ways from $h$.

For $t\ge d-3$, (1) gives $b<3n$. Allow up to four core edge directions to be prescribed in advance. Call a pair of distinct core vertices poor if it has fewer than $s/3$ common neighbors in $H$. There is an orientation respecting these prescriptions with core diameter at most three, and distance at most two in both directions on all nonpoor pairs.

To see this, each endpoint of a poor pair has at least $A=0.63s$ exclusive neighbors, meaning neighbors other than the other endpoint which are not its neighbors. Indeed $s-t-1-s/3\ge 2s/3-d>A$. Each endpoint has at least $A$ nonneighbors, so there are at most $2b/A<10d$ endpoints of poor pairs. The two exclusive sets of a poor pair are disjoint. Between them there is a matching of size at least
$$ A-b/A\ \ge\ 0.48s .$$
The complete bipartite graph splits into cyclic shift matchings saturating its smaller side, one of which loses at most $b/A$ edges. Here $n=ds$ and $s\ge32d$. We get edge-disjoint three-step paths for this pair. For the other pairs use the two-step paths through common neighbors. At most four paths per ordered pair can touch prescribed edges. Independent fair orientations of all free edges bound the probability of any failure by
$$
 n^2(3/4)^{s/3-4}+(10d)^2(7/8)^{0.48s-4}<1. \tag{2}
$$
For a numerical check, $s\ge160$, $n\le s^2/32$ and $d\le s/32$. On $160+3j\le s<163+3j$, use the upper endpoint for polynomial factors and the lower for exponents. The resulting bounds decrease geometrically, with ratios at most $(166/163)^4(3/4)$ and $(166/163)^2(7/8)$, respectively. At $j=0$ the sum is below $0.70$ even rounding the exponents down to 49 and 72. The same estimates give the earlier coloring bound, since $1-s+4d\le-s/2$. See [bounds.py](bounds.py).

This settles $t=d-3$. In the two remaining cases, $m=t+1$ and
$$
\begin{array}{c|c|c|c}
 t& b\text{ at most}&\text{core diameter}&\text{rooted diameter sufficient}\\\hline
 d-2&M-4+(z-m)&3&m-2\\
 d-1&z-m-2&2&m-2 .
\end{array} \tag{3}
$$
The second row has $b\le ts-d-2=n-s-d-2$, so every pair has at least $M-2-b\ge s+1$ common neighbors. Every core distance is at most two in the orientation of §2.

## 3. The finite rooted lemma

The root and $B$ are distinguished. All bridges of $S$ are incident with $0$ and lead to $B$, since only these edges can have multiplicity. Every degree-two vertex of $S$ outside $\{0\}\cup B$ lies in a triangle by §1.

If some directed distance is $m-1$, its shortest path visits all vertices. It is unique, since each distance layer from the source then has one vertex. In this path record the predecessor $u$ and successor $v$ of $0$ as a **request** $(u,v)$. Write $u=0$ if the path starts at the root and $v=0$ if it ends there. A request means that the passage through the core needs one step less than the general bound in (3). Thus for $uv\ne0$ we need a short path from the outgoing contact of $u$ to the incoming contact of $v$. A zero in either position denotes an arbitrary core vertex in that position. All shorter rooted paths satisfy the target bound automatically. We write $e=|E(S)|-m$.

**Finite lemma.** For $m\ge4$, the rooted graph either admits a strong orientation of diameter at most $m-2$, or it has a strong orientation of one of the following forms, up to relabeling. Only the listed requests occur.

| Form | Restrictions | Requests |
|---|---|---|
| Single contacts | $B=\varnothing$, $e\le1$ | unrestricted |
| One crossing | $B\subseteq\{u,v\}$, $e\le2$ | $(u,v)$ |
| Two crossings | $B=\{u,v\}$, $e\le1$ | $(u,v),(v,u)$ |
| Successive crossings | $B=\{v\}$, $e\le1$ | $(u,v),(v,w)$ |
| T4 | $m=4$, $B=\{1\}$, edges $01,12,13,23$ | $(0,1),(1,0)$ |
| T5 | $m=5$, $B=\{4\}$, edges $03,04,12,13,23,34$ | $(0,4),(3,4)$ |
| T6 | $m=6$, $B=\{1\}$, edges $01,12,15,25,34,35,45$ | $(0,1)$ |

Letters $u,v,w$ in the table stand for distinct nonroot vertices. In the last three rows the coordinates are literal vertex labels.

**Reduction to bounded order.** If $|B|\ge3$, every directed Hamilton path would have a forward shortcut, since the root has at most two consecutive neighbors on that path and is joined in both directions to at least three vertices. Thus we may assume $|B|\le2$. Split $S$ at all bridges. There is one root component and at most two branch components, each attached directly to $0$. If there are two branches and the root component is nontrivial, deleting $0$ leaves at least three components and there is no Hamilton path. A branch has no other multiple root edge. In a branch distinguish the endpoint of its bridge as its local root, and take its local multiple set to be empty.

If any component of order $a$ admits diameter at most $a-2$, orient all the others strongly and use both directions on the bridges. A simple route along the component tree then saves at least one step compared with $m-1$, either by skipping vertices or by using the improved component. In particular by [Boriboon–Kittipassorn, Theorem 2](https://arxiv.org/pdf/2508.17569#page=2) each remaining component has at most $a+2$ edges. This edge bound is automatic when $a\le4$.

Each component now has order at most ten. Other than its local root and at most two multiple neighbors, every degree-two vertex is in a triangle, since bridges meet only exceptional vertices. A component of order greater than one has minimum degree two. If it is a cycle, its order is at most three. Otherwise suppress the internal vertices of all paths between vertices of degree at least three, allowing paths back to the same vertex. Call the latter vertices branch vertices in this paragraph. With $h$ branch vertices there are at most $h+2$ paths. A loop path can contain at most two ordinary degree-two vertices, as one in a triangle on a loop requires a triangle loop. For $h=1$ there are at most three loops, giving order at most $1+6+3=10$.

If $h\ge2$, let $\ell$ be the number of loop paths. Each branch vertex has at least two nonloop incidences, since the component is bridgeless. The total degree excess above two is at most four and at least $h+\ell$ (a vertex with $j\ge1$ loops contributes at least $2j\ge1+j$). An ordinary degree-two vertex on a nonloop path must be its sole internal vertex, with the endpoints also joined by an edge. Removing all such paths leaves the branch vertices connected. At least $h-1$ nonloop paths therefore remain, so there were at most $3-\ell$ removed. The order is at most $h+2\ell+(3-\ell)+3\le10$.

**Finite verification.** Start with every cycle of order 3 through 10. Add at most two ears, always keeping the order at most 10. An ear may be a missing edge or a path with new interior and old ends, with coincident ends allowed for a cycle. These operations generate every nontrivial bridgeless component under the edge bound. While there are outside vertices, any outside component has at least two edges back, giving the next ear. After all vertices are included add leftover edges. Each ear increases the edge count minus the vertex count by one. Choose every possible local root and every subset of at most two of its neighbors as multiple, subject to the triangle rule. Include the singleton. Relabelings in [kernel.py](kernel.py) always keep the root and multiple set distinguished.

This gives 202 rooted components. There are positive shorter-diameter certificates for 169. For the 33 retained components, 11 are eligible as branches. Combining them as above gives 352 inputs, 346 of order at least four. There are 302 more shorter-diameter certificates, leaving 44 inputs, with counts $4,33,2,2,1,1,1$ in the successive rows of the table. The [witnesses](witnesses.json) encode directed out-neighborhoods as bit masks. Run [verify.py](verify.py) to regenerate coverage, validate each direction, compute all distances by Floyd–Warshall and verify the stated forms. Its optional `--geng` check regenerates the components with nauty. See the [verification log](verify.log). The solver [certify.py](certify.py) is unnecessary for verification. No negative conclusion from a failed orientation search is used. This proves the finite lemma.

## 4. When there are $d-2$ low vertices

We need core distances at most **two** for the requests. Here $b<2n$ by (1). At most $4d$ vertices occur in poor pairs. Otherwise select a poor pair and $4d-1$ additional endpoints. The first pair accounts for more than $M-2-s/3$ missing edges. Adding the individual nonneighbor bounds for the additional endpoints yields
$$
 b>M-2-s/3+(4d-1)0.63s-\binom{4d+1}2>2n .
$$
For the last inequality use $d+2\le n/100$, $s/3\le n/15$, $4d-1\ge3.8d$ and $\binom{4d+1}2<0.27n$.

If a vertex in $B$ has at least $4d+2$ contacts, assign it two distinct ones outside every poor pair, one for each direction. In every applicable row of the finite lemma all requests involve that vertex, so this suffices. Assign all other contacts arbitrarily subject to the directions. Assume now each $k_v\le4d+1$. In every row $e\le2$ and $|B|\le2$, so (3) gives $b\le M+8d$. There is at most **one** poor pair. Disjoint poor pairs would give $b>2(M-2-s/3)-4>M+8d$. For poor pairs $a,c$ and $a,f$ with $D=d_H(a)$, count missing edges at $a$, then from $c,f$ to $N_H(a)$, to get
$$
 b>M-1-D+2(D-1-s/3)-1\ge M+s/3-d-4>M+8d.
$$

If $b\le M-3$, any adjacent pair has a common neighbor and any nonadjacent pair has at least two. Prescribe both directions of travel for the one poor pair, if present, using the edge and a reverse two-step route when adjacent or two distinct intermediate vertices otherwise. At most four edge directions are needed. The core orientation of §2 now has diameter two. This covers the single-contacts row, among others. When $b\le M-2$, any nonadjacent pair has a common neighbor, so **one** requested direction on the poor pair can always be prescribed. We can therefore assume $b\ge M-2$ and argue as follows.

* **One crossing.** With no multiple neighbor we have $b\le M-2$, so prescribe the needed direction if necessary. Otherwise choose a contact of the multiple vertex to avoid the unique poor pair with the other selected contact. Equal contacts are allowed for distinct vertices. Use a different contact for the other direction at a multiple vertex.
* **Two crossings.** Take any two contacts on each side. Choose a matching between those two pairs avoiding the poor pair, exactly as in the [diameter-four argument](../four/large.md). Of the two matchings, at most one can use a given forbidden unordered pair. If the pair occurs twice, the occurrences belong to the same matching. Use one matched pair per request.
* **Successive crossings.** Put $k=k_v$. If $k\ge3$, each of the two requests excludes at most one contact of $v$. Choose distinct permissible contacts. For $k=2$, (3) gives $b\le M-2$. The two requests cannot ask for opposite directions on the same poor pair, since the incoming and outgoing contacts at $v$ are distinct. Prescribe at most one direction.
* **T4.** Here $b\le M-4+k_1-1$. For $k_1\ge4$, take two contacts outside the poor pair. For $k_1\le3$ we have $b\le M-2$. With incoming contact $q$ and outgoing contact $p$ we want every vertex to reach $q$ and to be reached from $p$ within two steps. If both conditions concern the poor pair, it is $\{p,q\}$ and both ask for $p\to q$ in at most two steps. Hence at most one prescription of a short path is needed.
* **T5 and T6.** Every request ends at the multiple vertex. If it has at least three contacts, choose its incoming contact outside the poor pair. Otherwise $b\le M-2$ and at most one direction toward this contact needs prescribing.

The orientation from §2 and the lifting rule settle this case.

## 5. When there are $d-1$ low vertices

Here the unprescribed core diameter is two. The requests need **one** step in the core. Single contacts alone with $e\le1$ would imply $b<0$. T4 is excluded by $m=d\ge5$.

**One crossing.** Let $P,Q$ be the contact sets of $u,v$, of sizes $p,q$ respectively. Since $B\subseteq\{u,v\}$ and $e\le2$, (3) gives $b\le p+q-2$. Thus some two contacts are equal or adjacent, as otherwise $pq\le b$. Use them for the request, prescribing the edge direction if needed.

**Two crossings.** Here $p,q\ge2$ and $b\le p+q-3$. We require two matches between $P,Q$, each joining equal or adjacent contacts, with distinct contacts on each side. Two common contacts suffice. With exactly one common contact $a$, match it to itself if there is an edge between $P-\{a\}$ and $Q-\{a\}$. If there is no such edge, these two sets cost $(p-1)(q-1)\ge p+q-3$ missing edges. All other edges must then be present, so match $a$ to a vertex on each opposite side. If $P,Q$ are disjoint, a bipartite graph without two disjoint edges has all edges incident to one vertex, or is empty. Taking $p\le q$ gives at least $pq-q>p+q-3$ missing edges. This proves existence. Use one match for each direction. In the shared-contact case with two nonequal matches, the two edges at $a$ have different other ends. The prescriptions never conflict.

**Successive crossings.** The middle vertex $v$ has $k=k_v$ contacts and $b\le k-2$. At least two of its contacts are equal or adjacent to the contact of $u$, and the same holds for the contact of $w$. Choose distinct incoming and outgoing contacts at $v$ meeting the two requirements. The arcs prescribed by the requests cannot be opposite on one edge, since the two chosen contacts at $v$ differ.

In each of these three cases the core orientation of §2 realizes the prescriptions. Unused directions on multiple root edges can be realized by any other contact of that vertex.

**T5 and T6.** These require a separate orientation. Let $y$ be the multiple vertex with contact set $Y$ of size $k$. In both cases $b\le k-2$. For T5 take $q$ to be the single contact of vertex 3. For T6 choose $q$ arbitrarily in $Y$. Put $P=Y-\{q\}$ and $H_0=H-P$. Direct $y\to P$ and all available edges from $P$ to $H_0$. Each vertex of $H_0$ has a neighbor in $P$ since $|P|\ge k-1>b$.

Orient the edges within $H_0$ so that every vertex in $H$ reaches every vertex of $H_0$ in at most two steps. For distinct such endpoints there are at least $M-|P|-2-b\ge n-d-2k>s/3$ common neighbors in $H_0$. With independent fair orientations inside $H_0$, each two-step trial has probability at least $1/4$, independently for a fixed ordered pair. The failure bound $n^2(3/4)^{s/3}<1$ follows from (2).

* **T5.** Direct $q\to3\to4\to P$, and orient the triangle on $1,2,3$ cyclically. Every vertex of $H$ reaches 3 in at most three steps, hence the whole graph in at most five. Vertex 3 reaches any vertex of $P$ in two steps and any vertex of $H_0$ in three. Either triangle vertex needs at most two steps to 3. Vertex 4 reaches $H_0$ in two steps, so reaches 3 within three and the rest of the triangle within five.
* **T6.** Direct $q\to1\to P$, $1\to5\to2\to1$ and a directed triangle on $3,4,5$. Among low vertices, 1 reaches all in at most three steps and all reach 1 in at most four. Every core vertex reaches 1 via $q$ within three steps, and 1 reaches the entire core within two via $P$. All distances are therefore at most six, using also the bound of four for routes within the two triangles via 5 and the direct route from 1 to $P$.

This exhausts the finite lemma and completes the induction.

## Verification and scope

From this directory run `python3 bounds.py` and `python3 verify.py`. To regenerate the witnesses first run `python3 certify.py`. With nauty 2.9.3 installed, set `GENG` to its executable and run `python3 verify.py --geng` to compare enumerators. This is a mathematical proof with a finite computational step. There is no claim of formal verification in a proof assistant. The theorem makes no assertion about the intermediate values $d\ge5,\ d+2\le n<32d^2$.
