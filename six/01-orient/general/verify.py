"""Check coverage and every directed route in witnesses.json.

Requires only Python 3. The solver and its BFS are never called.
"""
import itertools
import json
from collections import Counter
from pathlib import Path
from kernel import Graph, components, normalize, geng


def decode(rows):
    entries = {}
    for n, edges, multiple, arcs in rows:
        graph = Graph(n, tuple(tuple(e) for e in edges), tuple(multiple))
        assert graph not in entries
        entries[graph] = arcs
    return entries


def routes(g, arcs):
    """Independently validate the mixed orientation, then use Floyd-Warshall."""
    n = g.n
    assert len(arcs) == n
    assert all(0 <= mask < 1 << n and not (mask >> i & 1) for i, mask in enumerate(arcs))
    adj = [[arcs[i] >> j & 1 for j in range(n)] for i in range(n)]
    for i, j in itertools.combinations(range(n), 2):
        assert adj[i][j] + adj[j][i] == ((i,j) in g.edges) + (i == 0 and j in g.multi)
    dist = [[0 if i == j else 1 if adj[i][j] else n for j in range(n)] for i in range(n)]
    for k, i, j in itertools.product(range(n), repeat=3):
        dist[i][j] = min(dist[i][j], dist[i][k]+dist[k][j])
    assert max(map(max, dist)) <= n-1
    result = set()
    for i, j in itertools.permutations(range(n), 2):
        if dist[i][j] != n-1:
            continue
        order = sorted(range(n), key=lambda x: dist[i][x])
        assert [dist[i][v] for v in order] == list(range(n))
        assert order[0] == i and order[-1] == j
        assert all(adj[u][v] for u, v in zip(order, order[1:]))
        pos = order.index(0)
        result.add((order[pos-1] if pos else 0, order[pos+1] if pos < n-1 else 0))
    return result


def combined(root, branches):
    n = root.n
    edges = list(root.edges)
    multi = list(root.multi)
    for h in branches:
        edges.append((0,n))
        multi.append(n)
        edges.extend((n+i,n+j) for i,j in h.edges)
        n += h.n
    return normalize(n, edges, multi)


def classify(g, d):
    """The rows in the finite lemma of proof.md, in a fixed priority order."""
    if not d:
        return 'short'
    b = set(g.multi)
    e = len(g.edges)-g.n
    if not b and e <= 1:
        return 'single contacts'
    if len(d) == 1:
        (u,v), = d
        if u and v and b <= {u,v} and e <= 2:
            return 'one crossing'
    if len(d) == 2 and e <= 1:
        for (u,v),(w,z) in itertools.permutations(d):
            if u and v and (u,v) == (z,w) and b == {u,v}:
                return 'two crossings'
            if u and v == w and z and b == {v} and u != z:
                return 'successive crossings'
    tail = Graph(4, ((0,1),(1,2),(1,3),(2,3)), (1,))
    five = Graph(5, ((0,3),(0,4),(1,2),(1,3),(2,3),(3,4)), (4,))
    six = Graph(6, ((0,1),(1,2),(1,5),(2,5),(3,4),(3,5),(4,5)), (1,))
    if g == tail and d == {(0,1),(1,0)}:
        return 'T4'
    if g == five and d == {(0,4),(3,4)}:
        return 'T5'
    if g == six and d == {(0,1)}:
        return 'T6'
    raise AssertionError((g, d))


def verify(crosscheck=False):
    first, second = map(decode, json.loads(Path(__file__).with_name('witnesses.json').read_text()))
    assert set(first) == set(components())
    if crosscheck:
        assert set(first) == set(components(geng))
        print("Independent nauty geng component generation agrees")
    rem = []
    for g, arcs in first.items():
        if arcs is None:
            rem.append(g)
        else:
            assert g.n > 1 and not routes(g, arcs)
    branches = sorted(g for g in rem if not g.multi)
    required = set()
    for g in rem:
        for k in range(3-len(g.multi)):
            if k == 2 and g.n > 1:
                continue
            for extra in itertools.combinations_with_replacement(branches, k):
                required.add(combined(g, extra))
    assert set(second) == {g for g in required if g.n >= 4}
    print("Components",len(first),"retained",len(rem),"branch choices",len(branches))
    print("Combinations",len(required),"order at least four",len(second))
    rows = Counter()
    for g, arcs in second.items():
        tag = classify(g,routes(g,arcs))
        rows[tag] += 1
        if tag != 'short':
            assert g.n <= 9
    for key, value in sorted(rows.items()):
        print(key, value)
    print("All coverage and orientation checks passed")


if __name__ == '__main__':
    import sys
    verify('--geng' in sys.argv)
