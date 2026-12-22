#!/usr/bin/env python3
"""Independent symbolic GF(p) GCD and factorization verifier for Casas-Alvero degree 12 search."""

import json
from math import comb
from pathlib import Path
from sympy import GF, Poly, Symbol, gcd


def poly_str(coeffs_0_to_12):
    terms = []
    for j in range(12, -1, -1):
        c = coeffs_0_to_12[j]
        if c == 0:
            continue
        if j == 0:
            terms.append(f"{c}")
        elif j == 1:
            terms.append("x" if c == 1 else f"{c}*x")
        else:
            terms.append(f"x^{j}" if c == 1 else f"{c}*x^{j}")
    return " + ".join(terms) if terms else "0"


def format_factor_list(fac_list, p):
    out = []
    for fac, mult in fac_list:
        coeffs = [int(c) % p for c in reversed(fac.all_coeffs())]
        # pad to len 13 for formatting
        padded = coeffs + [0] * (13 - len(coeffs))
        s = poly_str(padded)
        if mult > 1:
            out.append(f"({s})^{mult}")
        else:
            out.append(f"({s})")
    return " * ".join(out)


def verify_file(in_path: Path, out_path: Path):
    data = json.loads(in_path.read_text())
    p = data["p"]
    dom = GF(p)
    x = Symbol("x")

    seen_full_polys = set()
    verified_examples = []

    # Detailed breakdown counters (orbits and polynomials)
    counts = {
        "total_orbits_verified": 0,
        "total_polynomials_verified": 0,
        "pure_power_polynomials": 0,
        "split_orbits": 0,
        "split_polynomials": 0,
        "nonsplit_orbits": 0,
        "nonsplit_polynomials": 0,
        "all_k_base_only_orbits": 0,       # every g_k splits completely over F_p
        "all_k_base_only_polynomials": 0,
        "all_k_has_base_some_mixed_orbits": 0,  # every g_k has >=1 F_p root, some g_k also has ext factor
        "all_k_has_base_some_mixed_polynomials": 0,
        "some_k_extension_only_orbits": 0, # at least one k has g_k with NO F_p root
        "some_k_extension_only_polynomials": 0,
        "nonsplit_all_k_has_base_orbits": 0,
        "nonsplit_all_k_has_base_polynomials": 0,
        "nonsplit_some_k_extension_only_orbits": 0,
        "nonsplit_some_k_extension_only_polynomials": 0,
        "common_root_across_all_k_orbits": 0,
        "common_root_across_all_k_polynomials": 0,
        "extension_only_k_histogram": {str(k): 0 for k in range(1, 12)},  # polynomial count
        "extension_only_k_orbit_histogram": {str(k): 0 for k in range(1, 12)},
        "max_ext_factor_deg_in_gcds": 0,
    }

    for idx, ex in enumerate(data["examples"]):
        coeffs = ex["coeffs_0_to_12"]
        assert len(coeffs) == 13
        assert coeffs[12] == 1 and coeffs[11] == 0 and coeffs[0] == 0

        # Check scaling orbit disjointness and exact orbit size
        orbit_members = set()
        for mu in range(1, p):
            inv_mu = pow(mu, -1, p)
            scaled = tuple((coeffs[j] * pow(inv_mu, 12 - j, p)) % p for j in range(13))
            orbit_members.add(scaled)
        assert len(orbit_members) == ex["orbit_size"], (
            f"Orbit size mismatch at idx {idx}: {len(orbit_members)} != {ex['orbit_size']}"
        )
        for m in orbit_members:
            assert m not in seen_full_polys, f"Duplicate scaled polynomial across orbits at idx {idx}"
            seen_full_polys.add(m)

        # Build symbolic Poly over GF(p)
        f_poly = Poly(list(reversed(coeffs)), x, domain=dom)
        _, f_factors = f_poly.factor_list()
        f_splits = all(fac.degree() == 1 for fac, _ in f_factors)
        assert f_splits == ex["splits_over_fp"], f"Split mismatch at idx {idx}"

        is_pure_x12 = (coeffs == [0] * 12 + [1])
        if is_pure_x12:
            counts["pure_power_polynomials"] += ex["orbit_size"]

        all_gcds_poly = f_poly
        per_k_details = []
        any_k_ext_only = False
        any_k_mixed = False

        for k in range(1, 12):
            fk_coeffs_asc = [0] * (13 - k)
            for j in range(k, 13):
                fk_coeffs_asc[j - k] = (comb(j, k) * coeffs[j]) % p
            fk_poly = Poly(list(reversed(fk_coeffs_asc)), x, domain=dom)

            if fk_poly.is_zero:
                gk = f_poly.monic()
            else:
                gk = gcd(f_poly, fk_poly).monic()

            assert gk.degree() == ex["gcd_deg_1_to_11"][k - 1] > 0, (
                f"GCD deg mismatch at idx {idx}, k={k}: {gk.degree()} != {ex['gcd_deg_1_to_11'][k-1]}"
            )

            all_gcds_poly = gcd(all_gcds_poly, gk).monic()

            _, g_factors = gk.factor_list()
            base_roots = []
            ext_factors = []
            for fac, mult in g_factors:
                d = fac.degree()
                if d == 1:
                    # fac = x + c0 -> root is -c0 mod p
                    c0 = int(fac.all_coeffs()[1])
                    r = (-c0) % p
                    base_roots.append({"root": r, "mult": mult})
                else:
                    if d > counts["max_ext_factor_deg_in_gcds"]:
                        counts["max_ext_factor_deg_in_gcds"] = d
                    ext_factors.append({
                        "deg": d,
                        "mult": mult,
                        "factor": format_factor_list([(fac, 1)], p),
                    })

            has_base = len(base_roots) > 0
            g_splits = len(ext_factors) == 0
            assert has_base == ex["gcd_has_base_root_1_to_11"][k - 1], f"has_base mismatch idx {idx} k={k}"
            assert g_splits == ex["gcd_splits_over_fp_1_to_11"][k - 1], f"g_splits mismatch idx {idx} k={k}"

            if not has_base:
                any_k_ext_only = True
                counts["extension_only_k_histogram"][str(k)] += ex["orbit_size"]
                counts["extension_only_k_orbit_histogram"][str(k)] += 1
                kind = "extension_only"
            elif ext_factors:
                any_k_mixed = True
                kind = "mixed_base_and_ext"
            else:
                kind = "base_only"

            per_k_details.append({
                "k": k,
                "fk_is_zero": bool(fk_poly.is_zero),
                "gcd_deg": gk.degree(),
                "kind": kind,
                "base_roots": base_roots,
                "ext_factors": ext_factors,
            })

        assert (not any_k_ext_only) == ex["all_k_have_base_root"], f"all_k_base mismatch idx {idx}"

        counts["total_orbits_verified"] += 1
        counts["total_polynomials_verified"] += ex["orbit_size"]

        if f_splits:
            counts["split_orbits"] += 1
            counts["split_polynomials"] += ex["orbit_size"]
        else:
            counts["nonsplit_orbits"] += 1
            counts["nonsplit_polynomials"] += ex["orbit_size"]

        if any_k_ext_only:
            counts["some_k_extension_only_orbits"] += 1
            counts["some_k_extension_only_polynomials"] += ex["orbit_size"]
            if not f_splits:
                counts["nonsplit_some_k_extension_only_orbits"] += 1
                counts["nonsplit_some_k_extension_only_polynomials"] += ex["orbit_size"]
        else:
            if not f_splits:
                counts["nonsplit_all_k_has_base_orbits"] += 1
                counts["nonsplit_all_k_has_base_polynomials"] += ex["orbit_size"]
            if any_k_mixed:
                counts["all_k_has_base_some_mixed_orbits"] += 1
                counts["all_k_has_base_some_mixed_polynomials"] += ex["orbit_size"]
            else:
                counts["all_k_base_only_orbits"] += 1
                counts["all_k_base_only_polynomials"] += ex["orbit_size"]

        common_all_k_deg = all_gcds_poly.degree()
        if common_all_k_deg > 0:
            counts["common_root_across_all_k_orbits"] += 1
            counts["common_root_across_all_k_polynomials"] += ex["orbit_size"]

        verified_examples.append({
            "poly_str": poly_str(coeffs),
            "coeffs_0_to_12": coeffs,
            "orbit_size": ex["orbit_size"],
            "is_pure_x12": is_pure_x12,
            "splits_over_fp": f_splits,
            "f_factorization": format_factor_list(f_factors, p),
            "f_factor_degrees": sorted([fac.degree() for fac, mult in f_factors for _ in range(mult)]),
            "all_k_have_base_root": not any_k_ext_only,
            "any_k_mixed": any_k_mixed,
            "common_gcd_all_k_deg": common_all_k_deg,
            "per_k": per_k_details,
        })

    assert counts["total_orbits_verified"] == data["passing_orbits"]
    assert counts["total_polynomials_verified"] == data["passing_polynomials"]
    assert counts["split_polynomials"] == data["split_passing_polynomials"]
    assert counts["nonsplit_polynomials"] == data["nonsplit_passing_polynomials"]
    assert counts["some_k_extension_only_polynomials"] == data["some_k_extension_only_polynomials"]

    out = {
        "p": p,
        "total_search_space": data["total_polynomials"],
        "total_orbits_searched": data["total_orbits"],
        "verified_counts": counts,
        "verified_examples": verified_examples,
    }
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"SymPy verified p={p}: {counts['total_orbits_verified']} orbits / {counts['total_polynomials_verified']} polys OK")
    print("  Breakdown:", json.dumps({k: v for k, v in counts.items() if "histogram" not in k}, indent=2))
    print("  ext_only_k_orbits:", counts["extension_only_k_orbit_histogram"])


if __name__ == "__main__":
    base = Path("/Users/piousvir/Documents/math/five/04-casas/agy-coeff")
    verify_file(base / "f5.json", base / "f5_verified.json")
    verify_file(base / "f7.json", base / "f7_verified.json")
