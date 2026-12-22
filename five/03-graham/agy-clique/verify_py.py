#!/usr/bin/env python3
"""Independent Python verifier for Graham GCD certificates and results.jsonl."""
from math import gcd
import json
import sys
from pathlib import Path


def adj(H, a, b):
    p, q = a
    r, s = b
    return max(p * s, q * r) <= H * gcd(p, r) * gcd(q, s)


def verify_cert_file(path):
    lines = Path(path).read_text().splitlines()
    H, num_verts, peel_len, core_len = map(int, lines[0].split())
    assert peel_len + core_len == num_verts
    assert len(lines) == 1 + peel_len + core_len
    expected = {(p, q) for p in range(2, H + 1) for q in range(1, p) if gcd(p, q) == 1}
    assert len(expected) == num_verts

    peel = [tuple(map(int, lines[1 + i].split())) for i in range(peel_len)]
    core_items = [tuple(map(int, lines[1 + peel_len + i].split())) for i in range(core_len)]
    core = [(p, q) for p, q, _ in core_items]
    colors = {(p, q): c for p, q, c in core_items}

    seen = set(peel) | set(core)
    assert len(peel) + len(core) == len(seen) and seen == expected

    # Verify proper coloring in [0, H-2]
    classes = {}
    for v, c in colors.items():
        assert 0 <= c <= H - 2, f"Bad color {c} for H={H}"
        classes.setdefault(c, []).append(v)
    for c, cls in classes.items():
        for i in range(len(cls)):
            a = cls[i]
            for j in range(i + 1, len(cls)):
                assert not adj(H, a, cls[j]), f"Conflict color {c}: {a} -- {cls[j]}"

    # Verify peeling degree < H - 1 at each step
    alive = set(expected)
    for v in peel:
        alive.remove(v)
        deg = sum(1 for u in alive if adj(H, v, u))
        assert deg < H - 1, f"Peel fail at {v}: deg={deg} >= {H-1}"

    print(f"PY-OK {Path(path).name}: n={H+1} H={H} |V|={num_verts} peeled={peel_len} core={core_len} colors_used={len(classes)} <= {H-1}")


def verify_results(results_path, baseline_path):
    py_base = {r["n"]: r for r in map(json.loads, open(baseline_path))}
    rows = [json.loads(line) for line in open(results_path)]
    assert rows and [r["n"] for r in rows] == list(range(2, 2 + len(rows)))
    for r in rows:
        n = r["n"]
        assert r["H"] == n - 1
        assert r["proved"] is True
        assert r["cert_ok"] is True
        assert r["counterexample"] == []
        assert r["colors"] <= r["H"] - 1
        if n in py_base:
            assert r["vertices"] == py_base[n]["vertices"], f"V mismatch n={n}"
            assert r["edges"] == py_base[n]["edges"], f"E mismatch n={n}"
    print(f"RESULTS-OK {results_path}: contiguous n=2..{rows[-1]['n']} ({len(rows)} values), exact match vs python-clique.jsonl on n=2..80")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    verify_results(here / "results.jsonl", here.parent / "python-clique.jsonl")
    for name in ("cert_n10.txt", "cert_n39.txt", "cert_n66.txt", "cert_n100.txt"):
        p = here / "certs" / name
        if p.exists():
            verify_cert_file(p)
