# Graham GCD, Phase 1: maximum cliques at height H

Graph G_H: vertices are reduced p/q with q < p <= H. Edge u~v when the reduced
height max(num, den) of u/v is <= H. The vertex 1 is always added. A clique of
size H-1 plus 1 is an equality set {a_i} (min a_i scaled to 1) with
max a_i/gcd(a_i,a_j) = H.

Files:
- enum.c: C bitset branch-and-bound with greedy-coloring bound. Lists every
  clique of size H-1 (exhaustive). `cc -O2 -march=native -o enum enum.c && ./enum 2 80 > cliques.txt`
- cliques.txt (H=2..80), cliques_hi.txt (H=81..307; the 360 s timeout cut off H=308, which is not used).
- verify.py: checks every clique exactly with Fractions, classifies each, builds
  integer representatives, and runs an independent Bron-Kerbosch over all maximal cliques for H=2..14.
  `python3 verify.py cliques.txt cliques_hi.txt` writes classification.json.

Why omega(G_H u {1}) = H: if a clique of size H+1 existed, its H+1 subcliques
of size H would all be listed. At most 3 are listed for each H, and H+1 >= 3.

Result (H = 2..307, exhaustive):
- H=2: 1 clique ({1,2}; both families are the same set).
- H=4: 3 cliques: {1,2,3,4}, the reciprocal {3,4,6,12} = 12/{4,3,2,1}, and the exception {2,3,4,6}.
- Every other H: exactly 2 cliques: {1..H} and {L/H,...,L/1}.
- No exceptional family for H = 5..307.
