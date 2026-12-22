"""Plain Python graph6 decoder, bridgeless filter, and oriented diameter checker.
No external dependencies required (stdlib only).
"""

from collections import deque
from typing import List, Tuple, Optional


def decode_graph6(line: str) -> Tuple[int, List[Tuple[int, int]]]:
    """Decode a graph6 string into (n, edges) with 0 <= u < v < n."""
    s = line.strip()
    if not s:
        raise ValueError("Empty graph6 line")
    data = [ord(c) - 63 for c in s]
    if any(x < 0 or x > 63 for x in data):
        raise ValueError(f"Invalid graph6 char in {s!r}")

    idx = 0
    if data[0] < 63:
        n = data[0]
        idx = 1
    else:
        raise ValueError(f"Only n <= 62 supported, got header {data[0]}")

    needed_bits = n * (n - 1) // 2
    needed_bytes = (needed_bits + 5) // 6
    if len(data) - idx < needed_bytes:
        raise ValueError(f"Truncated graph6 line {s!r}")

    bits = []
    for b in data[idx : idx + needed_bytes]:
        for shift in range(5, -1, -1):
            bits.append((b >> shift) & 1)

    edges: List[Tuple[int, int]] = []
    k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]:
                edges.append((i, j))
            k += 1
    return n, edges


def is_connected(n: int, edges: List[Tuple[int, int]], skip_edge: Optional[int] = None) -> bool:
    if n <= 1:
        return True
    adj = [[] for _ in range(n)]
    for ei, (u, v) in enumerate(edges):
        if ei == skip_edge:
            continue
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * n
    seen[0] = True
    q = deque([0])
    cnt = 1
    while q:
        u = q.popleft()
        for w in adj[u]:
            if not seen[w]:
                seen[w] = True
                cnt += 1
                q.append(w)
    return cnt == n


def is_bridgeless(n: int, edges: List[Tuple[int, int]]) -> bool:
    """True iff graph is connected and has no bridge (2-edge-connected)."""
    if n <= 1:
        return True
    if not is_connected(n, edges):
        return False
    for ei in range(len(edges)):
        if not is_connected(n, edges, skip_edge=ei):
            return False
    return True


def oriented_diameter(n: int, edges: List[Tuple[int, int]], mask: int) -> int:
    """Compute exact diameter of orientation given by bitmask.
    Bit i == 0 means edges[i] = (u, v) is oriented u -> v.
    Bit i == 1 means edges[i] = (u, v) is oriented v -> u.
    Returns -1 if not strongly connected.
    """
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            adj[v].append(u)
        else:
            adj[u].append(v)
    diam = 0
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        seen = 1
        maxd = 0
        while q:
            u = q.popleft()
            du = dist[u]
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = du + 1
                    if du + 1 > maxd:
                        maxd = du + 1
                    seen += 1
                    q.append(w)
        if seen < n:
            return -1
        if maxd > diam:
            diam = maxd
    return diam


def oriented_diameter_from_arcs(n: int, arcs: List[Tuple[int, int]]) -> int:
    adj = [[] for _ in range(n)]
    for u, v in arcs:
        adj[u].append(v)
    diam = 0
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        q = deque([s])
        seen = 1
        maxd = 0
        while q:
            u = q.popleft()
            du = dist[u]
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = du + 1
                    if du + 1 > maxd:
                        maxd = du + 1
                    seen += 1
                    q.append(w)
        if seen < n:
            return -1
        if maxd > diam:
            diam = maxd
    return diam
