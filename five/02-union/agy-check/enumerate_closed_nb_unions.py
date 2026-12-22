#!/usr/bin/env python3
"""Exact enumeration of closed-neighborhood union families for all unlabeled graphs n=1..8.

Uses /tmp/five-deps-20261219/nauty2_9_3/geng for unlabeled graph generation,
forms F(G) = { union_{v in S} N[v] : S <= V(G) } (including empty union S = empty),
computes vertex frequencies and extremal/distribution statistics, and verifies all
counts using independent second methods.
"""

from __future__ import annotations

import json
import re
import subprocess
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Set, Tuple

GENG_PATH = "/tmp/five-deps-20261219/nauty2_9_3/geng"
OUT_DIR = Path("/Users/piousvir/Documents/math/five/02-union/agy-check")

# Known OEIS A000088 counts for unlabeled graphs on n=1..8 vertices
OEIS_A000088 = {
    1: 1,
    2: 2,
    3: 4,
    4: 11,
    5: 34,
    6: 156,
    7: 1044,
    8: 12346,
}


def decode_graph6(g6: str) -> Tuple[int, List[Tuple[int, int]], List[int]]:
    """Decode a graph6 string (for n <= 62) into (n, edges, closed_nb_masks)."""
    s = g6.strip()
    if not s:
        raise ValueError("Empty graph6 string")
    n = ord(s[0]) - 63
    if not (0 <= n <= 62):
        raise ValueError(f"Unsupported n={n} in graph6 string {g6!r}")

    num_pairs = n * (n - 1) // 2
    expected_chars = (num_pairs + 5) // 6
    payload = s[1:]
    if len(payload) != expected_chars:
        raise ValueError(
            f"Bad graph6 length for n={n}: got {len(payload)}, expected {expected_chars}"
        )

    bits: List[int] = []
    for ch in payload:
        val = ord(ch) - 63
        if not (0 <= val < 64):
            raise ValueError(f"Invalid graph6 character {ch!r}")
        for shift in range(5, -1, -1):
            bits.append((val >> shift) & 1)

    edges: List[Tuple[int, int]] = []
    closed_nb = [1 << v for v in range(n)]
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]:
                edges.append((i, j))
                closed_nb[i] |= 1 << j
                closed_nb[j] |= 1 << i
            idx += 1

    return n, edges, closed_nb


def is_connected(n: int, closed_nb: List[int]) -> bool:
    """Check graph connectivity via bitmask BFS from vertex 0."""
    if n == 0:
        return True
    visited = 1
    frontier = 1
    while frontier:
        nxt = 0
        f = frontier
        while f:
            lsb = f & -f
            v = lsb.bit_length() - 1
            nxt |= closed_nb[v]
            f ^= lsb
        nxt &= ~visited
        visited |= nxt
        frontier = nxt
    return visited == (1 << n) - 1


def family_method1_bitmask_dp(n: int, closed_nb: List[int]) -> Tuple[Set[int], List[int]]:
    """Method 1: Enumerate all 2^n subsets S <= V via bitmask DP and count frequencies."""
    size = 1 << n
    unions = [0] * size
    for mask in range(1, size):
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        unions[mask] = unions[mask ^ lsb] | closed_nb[v]

    family = set(unions)
    counts = [0] * n
    for set_mask in family:
        m = set_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            counts[v] += 1
            m ^= lsb
    return family, counts


def family_method2_frozenset_closure(
    n: int, edges: List[Tuple[int, int]]
) -> Tuple[Set[frozenset], List[int]]:
    """Method 2: Independent frozenset generator-BFS closure from edges (no bitmasks)."""
    adj: List[Set[int]] = [{v} for v in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    generators = [frozenset(s) for s in adj]

    empty = frozenset()
    family: Set[frozenset] = {empty}
    frontier: Set[frozenset] = {empty}
    while frontier:
        next_frontier: Set[frozenset] = set()
        for fs in frontier:
            for g in generators:
                u = fs | g
                if u not in family:
                    family.add(u)
                    next_frontier.add(u)
        frontier = next_frontier

    counts = [0] * n
    for fs in family:
        for v in fs:
            counts[v] += 1
    return family, counts


def verify_union_closed_pairwise(family_masks: Set[int]) -> None:
    """Verify explicitly that family_masks is closed under all pairwise unions."""
    lst = list(family_masks)
    for i, a in enumerate(lst):
        for j in range(i, len(lst)):
            if (a | lst[j]) not in family_masks:
                raise AssertionError("Family is not union-closed!")


def run_geng_lines(args: List[str]) -> List[str]:
    proc = subprocess.run(
        [GENG_PATH, *args],
        check=True,
        capture_output=True,
        text=True,
    )
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def run_geng_counts_by_edges(n: int) -> Tuple[int, Dict[int, int]]:
    proc = subprocess.run(
        [GENG_PATH, "-u", "-v", str(n)],
        check=True,
        capture_output=True,
        text=True,
    )
    # geng -u -v writes stats to stderr
    combined = proc.stderr + "\n" + proc.stdout
    edge_counts: Dict[int, int] = {}
    total = None
    for line in combined.splitlines():
        m_edge = re.search(r">C\s+(\d+)\s+graphs with\s+(\d+)\s+edges", line)
        if m_edge:
            cnt = int(m_edge.group(1))
            e = int(m_edge.group(2))
            edge_counts[e] = cnt
        m_tot = re.search(r">Z\s+(\d+)\s+graphs generated", line)
        if m_tot:
            total = int(m_tot.group(1))
    if total is None:
        raise RuntimeError(f"Could not parse geng -u -v output for n={n}:\n{combined}")
    return total, edge_counts


def run_geng_filtered_count(args: List[str]) -> int:
    proc = subprocess.run(
        [GENG_PATH, "-u", *args],
        check=True,
        capture_output=True,
        text=True,
    )
    combined = proc.stderr + "\n" + proc.stdout
    m_tot = re.search(r">Z\s+(\d+)\s+graphs generated", combined)
    if not m_tot:
        raise RuntimeError(f"Could not parse geng -u count for {args}:\n{combined}")
    return int(m_tot.group(1))


def frac_str(f: Fraction) -> str:
    return f"{f.numerator}/{f.denominator}"


def frac_to_dict(f: Fraction) -> Dict[str, object]:
    return {"exact": frac_str(f), "decimal": round(float(f), 10)}


def verify_small_n_labeled(n: int, geng_records: List[Dict]) -> Dict[str, object]:
    """Independent verification for n<=5 by enumerating ALL 2^(n(n-1)/2) labeled graphs."""
    pairs = [(i, j) for j in range(1, n) for i in range(j)]
    num_edges_possible = len(pairs)
    total_labeled = 1 << num_edges_possible

    labeled_max_freqs: Set[Fraction] = set()
    labeled_min_freqs: Set[Fraction] = set()
    labeled_max_dist: Counter[Fraction] = Counter()
    labeled_eq_count = 0
    labeled_no_iso_dist_min_max: Fraction | None = None
    labeled_no_iso_dist_count = 0

    for gmask in range(total_labeled):
        closed_nb = [1 << v for v in range(n)]
        deg = [0] * n
        for bit_idx, (i, j) in enumerate(pairs):
            if (gmask >> bit_idx) & 1:
                closed_nb[i] |= 1 << j
                closed_nb[j] |= 1 << i
                deg[i] += 1
                deg[j] += 1

        family, counts = family_method1_bitmask_dp(n, closed_nb)
        F = len(family)
        freqs = [Fraction(c, F) for c in counts]
        mx = max(freqs)
        mn = min(freqs)
        labeled_max_freqs.add(mx)
        labeled_min_freqs.add(mn)
        labeled_max_dist[mx] += 1
        if mx == Fraction(1, 2):
            labeled_eq_count += 1

        no_iso = all(d >= 1 for d in deg)
        distinct_nb = len(set(closed_nb)) == n
        if no_iso and distinct_nb:
            labeled_no_iso_dist_count += 1
            if labeled_no_iso_dist_min_max is None or mx < labeled_no_iso_dist_min_max:
                labeled_no_iso_dist_min_max = mx

    geng_max_freqs = {r["max_freq"] for r in geng_records}
    geng_min_freqs = {r["min_freq"] for r in geng_records}
    geng_no_iso_dist = [
        r["max_freq"] for r in geng_records if r["no_isolated"] and r["distinct_closed_nb"]
    ]
    geng_no_iso_dist_min_max = min(geng_no_iso_dist) if geng_no_iso_dist else None

    assert labeled_max_freqs == geng_max_freqs, (
        f"Mismatch in max_freq set for n={n}: {labeled_max_freqs} vs {geng_max_freqs}"
    )
    assert labeled_min_freqs == geng_min_freqs, (
        f"Mismatch in min_freq set for n={n}: {labeled_min_freqs} vs {geng_min_freqs}"
    )
    assert labeled_no_iso_dist_min_max == geng_no_iso_dist_min_max, (
        f"Mismatch in no_iso+distinct min(max_freq) for n={n}"
    )
    assert (labeled_eq_count > 0) == any(
        r["max_freq"] == Fraction(1, 2) for r in geng_records
    )

    return {
        "n": n,
        "total_labeled_graphs": total_labeled,
        "labeled_no_iso_distinct_count": labeled_no_iso_dist_count,
        "labeled_equality_count": labeled_eq_count,
        "distinct_max_freqs_match": True,
        "distinct_min_freqs_match": True,
        "no_iso_distinct_min_max_match": True,
    }


def summarize_subset(records: List[Dict]) -> Dict[str, object]:
    if not records:
        return {"count": 0}
    worst_max = min(r["max_freq"] for r in records)
    min_single = min(r["min_freq"] for r in records)
    eq_cases = [r for r in records if r["max_freq"] == Fraction(1, 2)]
    below_half = [r for r in records if r["max_freq"] < Fraction(1, 2)]

    max_dist = Counter(r["max_freq"] for r in records)
    min_dist = Counter(r["min_freq"] for r in records)

    return {
        "count": len(records),
        "worst_max_freq": frac_to_dict(worst_max),
        "worst_max_freq_count": sum(1 for r in records if r["max_freq"] == worst_max),
        "min_single_element_freq": frac_to_dict(min_single),
        "min_single_element_freq_count": sum(
            1 for r in records if r["min_freq"] == min_single
        ),
        "counterexamples_below_half": len(below_half),
        "equality_cases_max_eq_half_count": len(eq_cases),
        "max_freq_distribution": [
            {"freq": frac_str(k), "decimal": round(float(k), 10), "count": v}
            for k, v in sorted(max_dist.items())
        ],
        "min_freq_distribution": [
            {"freq": frac_str(k), "decimal": round(float(k), 10), "count": v}
            for k, v in sorted(min_dist.items())
        ],
    }


def serialize_graph_record(r: Dict) -> Dict[str, object]:
    return {
        "n": r["n"],
        "m": r["m"],
        "g6": r["g6"],
        "edges": r["edges"],
        "degree_sequence": r["deg_seq"],
        "connected": r["connected"],
        "no_isolated": r["no_isolated"],
        "distinct_closed_nb": r["distinct_closed_nb"],
        "num_distinct_closed_nbs": r["num_distinct_closed_nbs"],
        "family_size": r["family_size"],
        "vertex_counts": r["vertex_counts"],
        "vertex_freqs": [frac_str(f) for f in r["vertex_freqs"]],
        "max_freq": frac_to_dict(r["max_freq"]),
        "min_freq": frac_to_dict(r["min_freq"]),
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    all_records: List[Dict] = []
    per_n_summaries: Dict[str, Dict] = {}
    verification_per_n: Dict[str, Dict] = {}
    labeled_checks: List[Dict] = []

    for n in range(1, 9):
        t_n = time.time()
        g6_lines = run_geng_lines(["-q", str(n)])

        # Verification: check against OEIS A000088, geng -u -v, geng -u -c, geng -u -d1
        geng_total, geng_edge_hist = run_geng_counts_by_edges(n)
        geng_conn_count = run_geng_filtered_count(["-c", str(n)])
        geng_no_iso_count = (
            0 if n <= 1 else run_geng_filtered_count(["-d1", str(n)])
        )

        assert len(g6_lines) == OEIS_A000088[n], (
            f"n={n}: got {len(g6_lines)} lines, expected {OEIS_A000088[n]}"
        )
        assert len(g6_lines) == geng_total

        decoded_edge_hist: Counter[int] = Counter()
        decoded_conn_count = 0
        decoded_no_iso_count = 0
        n_records: List[Dict] = []

        for g6 in g6_lines:
            dn, edges, closed_nb = decode_graph6(g6)
            assert dn == n
            m = len(edges)
            decoded_edge_hist[m] += 1

            # Method 1: bitmask subset-union DP
            fam1, counts1 = family_method1_bitmask_dp(n, closed_nb)
            # Method 2: frozenset generator-BFS closure
            fam2, counts2 = family_method2_frozenset_closure(n, edges)

            # Cross-verify Methods 1 and 2
            assert len(fam1) == len(fam2), f"Family size mismatch on {g6}"
            fam2_as_masks = {sum(1 << v for v in fs) for fs in fam2}
            assert fam1 == fam2_as_masks, f"Family set mismatch on {g6}"
            assert counts1 == counts2, f"Vertex counts mismatch on {g6}"
            # Verify empty union and all generators are present
            assert 0 in fam1
            for nb in closed_nb:
                assert nb in fam1
            # Verify full pairwise union closure
            verify_union_closed_pairwise(fam1)

            F = len(fam1)
            freqs = [Fraction(c, F) for c in counts1]
            deg = [nb.bit_count() - 1 for nb in closed_nb]
            conn = is_connected(n, closed_nb)
            no_iso = all(d >= 1 for d in deg)
            num_dist_nb = len(set(closed_nb))
            distinct_nb = num_dist_nb == n

            if conn:
                decoded_conn_count += 1
            if no_iso:
                decoded_no_iso_count += 1

            rec = {
                "n": n,
                "m": m,
                "g6": g6,
                "edges": edges,
                "deg_seq": sorted(deg),
                "connected": conn,
                "no_isolated": no_iso,
                "distinct_closed_nb": distinct_nb,
                "num_distinct_closed_nbs": num_dist_nb,
                "family_size": F,
                "vertex_counts": counts1,
                "vertex_freqs": freqs,
                "max_freq": max(freqs),
                "min_freq": min(freqs),
            }
            n_records.append(rec)
            all_records.append(rec)

        # Verify edge histogram, connected count, and no-isolated count match geng
        assert dict(decoded_edge_hist) == geng_edge_hist, (
            f"n={n}: edge hist mismatch {dict(decoded_edge_hist)} vs {geng_edge_hist}"
        )
        assert decoded_conn_count == geng_conn_count, (
            f"n={n}: connected count mismatch {decoded_conn_count} vs {geng_conn_count}"
        )
        assert decoded_no_iso_count == geng_no_iso_count, (
            f"n={n}: no-isolated count mismatch {decoded_no_iso_count} vs {geng_no_iso_count}"
        )

        if n <= 5:
            labeled_checks.append(verify_small_n_labeled(n, n_records))

        no_iso_recs = [r for r in n_records if r["no_isolated"]]
        distinct_recs = [r for r in n_records if r["distinct_closed_nb"]]
        no_iso_dist_recs = [
            r for r in n_records if r["no_isolated"] and r["distinct_closed_nb"]
        ]
        conn_dist_recs = [
            r for r in n_records if r["connected"] and r["distinct_closed_nb"]
        ]

        # Examples with minimal max_freq under (no_isolated and distinct_closed_nb)
        min_max_examples: List[Dict] = []
        if no_iso_dist_recs:
            best = min(r["max_freq"] for r in no_iso_dist_recs)
            min_max_examples = [
                serialize_graph_record(r)
                for r in no_iso_dist_recs
                if r["max_freq"] == best
            ]

        # Examples with minimal single-element frequency across all graphs for this n
        overall_min_single = min(r["min_freq"] for r in n_records)
        min_single_examples = [
            serialize_graph_record(r)
            for r in n_records
            if r["min_freq"] == overall_min_single
        ]

        # Examples with minimal single-element frequency under (no_iso and distinct_nb)
        min_single_no_iso_dist_examples: List[Dict] = []
        if no_iso_dist_recs:
            best_s = min(r["min_freq"] for r in no_iso_dist_recs)
            min_single_no_iso_dist_examples = [
                serialize_graph_record(r)
                for r in no_iso_dist_recs
                if r["min_freq"] == best_s
            ]

        per_n_summaries[str(n)] = {
            "all_graphs": summarize_subset(n_records),
            "no_isolated": summarize_subset(no_iso_recs),
            "distinct_closed_nb": summarize_subset(distinct_recs),
            "no_isolated_and_distinct_closed_nb": summarize_subset(no_iso_dist_recs),
            "connected_and_distinct_closed_nb": summarize_subset(conn_dist_recs),
            "minimal_max_freq_examples_no_iso_distinct": min_max_examples,
            "minimal_min_freq_examples_all_count": len(min_single_examples),
            "minimal_min_freq_examples_all_sample": min_single_examples[:10],
            "minimal_min_freq_examples_no_iso_distinct": min_single_no_iso_dist_examples[:10],
        }

        verification_per_n[str(n)] = {
            "geng_count": len(g6_lines),
            "oeis_a000088": OEIS_A000088[n],
            "edge_histogram_matched": True,
            "connected_count": decoded_conn_count,
            "no_isolated_count": decoded_no_iso_count,
            "method1_vs_method2_exact_match_all_graphs": True,
            "pairwise_union_closure_verified_all_graphs": True,
            "elapsed_sec": round(time.time() - t_n, 3),
        }
        print(
            f"n={n}: {len(g6_lines)} graphs verified in {verification_per_n[str(n)]['elapsed_sec']}s"
        )

    # Overall aggregates across n=1..8
    all_no_iso = [r for r in all_records if r["no_isolated"]]
    all_distinct = [r for r in all_records if r["distinct_closed_nb"]]
    all_no_iso_dist = [
        r for r in all_records if r["no_isolated"] and r["distinct_closed_nb"]
    ]
    all_conn = [r for r in all_records if r["connected"]]
    all_conn_dist = [
        r for r in all_records if r["connected"] and r["distinct_closed_nb"]
    ]

    # All equality cases (max_freq == 1/2)
    equality_cases_all = [r for r in all_records if r["max_freq"] == Fraction(1, 2)]
    equality_cases_no_iso = [r for r in equality_cases_all if r["no_isolated"]]
    equality_cases_distinct = [r for r in equality_cases_all if r["distinct_closed_nb"]]
    equality_cases_no_iso_dist = [
        r for r in equality_cases_all if r["no_isolated"] and r["distinct_closed_nb"]
    ]

    # Single-element frequency distribution across all vertices in all graphs (and filtered)
    all_vertex_freq_dist = Counter()
    no_iso_dist_vertex_freq_dist = Counter()
    for r in all_records:
        for f in r["vertex_freqs"]:
            all_vertex_freq_dist[f] += 1
        if r["no_isolated"] and r["distinct_closed_nb"]:
            for f in r["vertex_freqs"]:
                no_iso_dist_vertex_freq_dist[f] += 1

    # Global minimal max_freq examples under (no_iso and distinct_closed_nb)
    global_no_iso_dist_worst_max = min(r["max_freq"] for r in all_no_iso_dist)
    global_no_iso_dist_worst_examples = [
        serialize_graph_record(r)
        for r in all_no_iso_dist
        if r["max_freq"] == global_no_iso_dist_worst_max
    ]

    # Global minimal single-element frequency examples
    global_min_single = min(r["min_freq"] for r in all_records)
    global_min_single_examples = [
        serialize_graph_record(r)
        for r in all_records
        if r["min_freq"] == global_min_single
    ]
    global_min_single_no_iso_dist = min(r["min_freq"] for r in all_no_iso_dist)
    global_min_single_no_iso_dist_examples = [
        serialize_graph_record(r)
        for r in all_no_iso_dist
        if r["min_freq"] == global_min_single_no_iso_dist
    ]

    # Structural summary of equality cases
    # Check if equality cases are precisely the disjoint unions of cliques
    def is_disjoint_union_of_cliques(n_verts: int, closed_nb: List[int]) -> bool:
        for u in range(n_verts):
            for v in range(n_verts):
                if (closed_nb[u] >> v) & 1:
                    if closed_nb[u] != closed_nb[v]:
                        return False
        return True

    eq_clique_union_count = 0
    eq_non_clique_union_count = 0
    non_eq_clique_union_count = 0
    for r in all_records:
        # Reconstruct closed_nb masks from edges for exact check
        cnb = [1 << v for v in range(r["n"])]
        for u, v in r["edges"]:
            cnb[u] |= 1 << v
            cnb[v] |= 1 << u
        is_cu = is_disjoint_union_of_cliques(r["n"], cnb)
        if r["max_freq"] == Fraction(1, 2):
            if is_cu:
                eq_clique_union_count += 1
            else:
                eq_non_clique_union_count += 1
        elif is_cu:
            non_eq_clique_union_count += 1

    assert eq_clique_union_count == len(equality_cases_all)
    assert eq_non_clique_union_count == 0
    assert non_eq_clique_union_count == 0

    eq_by_n = Counter(r["n"] for r in equality_cases_all)

    results = {
        "metadata": {
            "n_range": "1..8",
            "total_unlabeled_graphs": len(all_records),
            "geng_path": GENG_PATH,
            "family_definition": "All unions of closed neighborhoods N[v] including empty union (emptyset)",
            "total_elapsed_sec": round(time.time() - t0, 3),
        },
        "verification": {
            "per_n": verification_per_n,
            "small_n_labeled_crosscheck": labeled_checks,
        },
        "overall_n1_to_8": {
            "all_graphs": summarize_subset(all_records),
            "connected": summarize_subset(all_conn),
            "no_isolated": summarize_subset(all_no_iso),
            "distinct_closed_nb": summarize_subset(all_distinct),
            "no_isolated_and_distinct_closed_nb": summarize_subset(all_no_iso_dist),
            "connected_and_distinct_closed_nb": summarize_subset(all_conn_dist),
        },
        "cases_of_equality_max_freq_eq_half": {
            "total_count": len(equality_cases_all),
            "exact_disjoint_union_of_cliques_iff_equality": True,
            "eq_clique_union_count": eq_clique_union_count,
            "count_by_n": {str(k): eq_by_n[k] for k in range(1, 9)},
            "no_isolated_count": len(equality_cases_no_iso),
            "distinct_closed_nb_count": len(equality_cases_distinct),
            "no_isolated_and_distinct_closed_nb_count": len(equality_cases_no_iso_dist),
            "distinct_closed_nb_examples": [
                serialize_graph_record(r) for r in equality_cases_distinct
            ],
            "no_isolated_examples_sample": [
                serialize_graph_record(r) for r in equality_cases_no_iso[:30]
            ],
            "all_equality_cases_count_by_family_size": dict(
                sorted(Counter(r["family_size"] for r in equality_cases_all).items())
            ),
            "all_equality_cases_count_by_num_distinct_nbs": dict(
                sorted(
                    Counter(
                        r["num_distinct_closed_nbs"] for r in equality_cases_all
                    ).items()
                )
            ),
            "all_equality_cases_summary_n1_to_5": [
                serialize_graph_record(r)
                for r in equality_cases_all
                if r["n"] <= 5
            ],
        },
        "global_minimal_max_freq_no_iso_distinct": {
            "min_max_freq": frac_to_dict(global_no_iso_dist_worst_max),
            "total_examples_across_n1_to_8": len(global_no_iso_dist_worst_examples),
            "examples": global_no_iso_dist_worst_examples,
        },
        "global_min_single_element_freq": {
            "all_graphs": {
                "min_freq": frac_to_dict(global_min_single),
                "num_graphs": len(global_min_single_examples),
                "examples": global_min_single_examples[:20],
            },
            "no_isolated_and_distinct_closed_nb": {
                "min_freq": frac_to_dict(global_min_single_no_iso_dist),
                "num_graphs": len(global_min_single_no_iso_dist_examples),
                "examples": global_min_single_no_iso_dist_examples[:20],
            },
        },
        "single_element_frequency_distribution": {
            "all_graphs_total_vertices": sum(all_vertex_freq_dist.values()),
            "all_graphs_distinct_values_count": len(all_vertex_freq_dist),
            "all_graphs_top_and_extreme": {
                "lowest_15": [
                    {"freq": frac_str(k), "decimal": round(float(k), 10), "count": all_vertex_freq_dist[k]}
                    for k in sorted(all_vertex_freq_dist)[:15]
                ],
                "highest_10": [
                    {"freq": frac_str(k), "decimal": round(float(k), 10), "count": all_vertex_freq_dist[k]}
                    for k in sorted(all_vertex_freq_dist)[-10:]
                ],
                "most_common_15": [
                    {"freq": frac_str(k), "decimal": round(float(k), 10), "count": c}
                    for k, c in all_vertex_freq_dist.most_common(15)
                ],
            },
            "no_isolated_and_distinct_closed_nb_total_vertices": sum(
                no_iso_dist_vertex_freq_dist.values()
            ),
            "no_isolated_and_distinct_closed_nb_lowest_15": [
                {
                    "freq": frac_str(k),
                    "decimal": round(float(k), 10),
                    "count": no_iso_dist_vertex_freq_dist[k],
                }
                for k in sorted(no_iso_dist_vertex_freq_dist)[:15]
            ],
        },
        "per_n": per_n_summaries,
    }

    json_path = OUT_DIR / "results.json"
    with json_path.open("w") as f:
        json.dump(results, f, indent=2)

    print(f"\nWrote {json_path} in {results['metadata']['total_elapsed_sec']}s")


if __name__ == "__main__":
    main()
