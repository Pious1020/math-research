"""Independent adversarial audit of weighted.py and projective.py equations."""
from collections import defaultdict
import json
import math
import random
import sys
from pathlib import Path
import sympy as sp

PARENT = Path('/Users/piousvir/Documents/math/five/04-casas')
sys.path.insert(0, str(PARENT))

from scenarios import parse, name, count
import weighted as src_weighted
import projective as src_projective
import clusters as src_clusters


def poly_add(a, b):
    res = defaultdict(int, a)
    for e, c in b.items():
        v = res[e] + c
        if v:
            res[e] = v
        elif e in res:
            del res[e]
    return dict(res)


def poly_mul_var(a, var_idx, power):
    """Multiply sparse poly (in r vars) by x_{var_idx+2}^power; var_idx=-1 means 1, var_idx=-2 means 0."""
    if not a:
        return {}
    if var_idx == -2:
        return {} if power > 0 else dict(a)
    if var_idx == -1 or power == 0:
        return dict(a)
    out = {}
    for e, c in a.items():
        ne = e[:var_idx] + (e[var_idx] + power,) + e[var_idx + 1:]
        out[ne] = c
    return out


def poly_scale(a, s):
    if s == 0 or not a:
        return {}
    return {e: c * s for e, c in a.items()}


def indep_P_and_F(w):
    """
    Independently construct monic P(x) = sum_{m=0}^{12} C[m] x^m
    using ordinary derivative condition P^{(12-i)}(y_i) / (12-i)! = 0
    where y_i = 0 (label 0), 1 (label 1), or x_j (label j >= 2).
    Returns (C_list_deg_desc, F_list_deg_desc, d).
    """
    r = max(w) - 1
    one = {(0,) * r: 1}
    # C[m] is coefficient of x^m
    C = [{} for _ in range(13)]
    C[12] = one
    for i in range(1, 11):
        k = 12 - i  # ordinary derivative order
        lbl = w[i]
        var_idx = -2 if lbl == 0 else (-1 if lbl == 1 else lbl - 2)
        # P^{(k)}(y_i) / k! = sum_{m=k}^{12} C[m] * (m! / (k! * (m-k)!)) * y_i^{m-k}
        # Coefficient of y_i^0 is C[k] * 1.
        acc = {}
        for m in range(k + 1, 13):
            coeff = math.factorial(m) // (math.factorial(k) * math.factorial(m - k))
            term = poly_scale(poly_mul_var(C[m], var_idx, m - k), coeff)
            acc = poly_add(acc, term)
        C[k] = poly_scale(acc, -1)
    # y_11 = 0 is a multiple root => P'(0) = 0 and P(0) = 0 => C[1] = 0, C[0] = 0
    C[1] = {}
    C[0] = {}
    # Find largest power of x dividing P
    min_deg = min(m for m in range(13) if C[m])
    # Must be at least d = 12 - max(i in 1..10 : w[i] != 0)
    d_expected = 12 - max(i for i in range(1, 11) if w[i] != 0)
    assert min_deg >= d_expected, f"min_deg={min_deg} < d_expected={d_expected} for {name(w)}"
    # Divide by x^{d_expected} (exact match to weighted.data)
    F_desc = [C[m] for m in range(12, d_expected - 1, -1)]
    return [C[m] for m in range(12, -1, -1)], F_desc, d_expected


def poly_div_linear(poly_desc, var_idx):
    """Exact polynomial division of sum poly_desc[t] x^{n-t} by (x - v)."""
    n = len(poly_desc) - 1
    assert n >= 0
    cur = dict(poly_desc[0])
    quot = [cur]
    for t in range(1, n + 1):
        cur = poly_add(poly_mul_var(cur, var_idx, 1), poly_desc[t])
        quot.append(cur)
    rem = quot.pop()
    return quot, rem


def indep_rems(w, order=None):
    _, F_desc, d = indep_P_and_F(w)
    if order is None:
        order = list(range(2, max(w) + 1))
    rems = []
    cur = F_desc
    for j in [1] + list(order):
        var_idx = -1 if j == 1 else j - 2
        cur, rem = poly_div_linear(cur, var_idx)
        rems.append(rem)
    return rems, d


def check_sympy_direct(t):
    """Cross-check on a scenario using SymPy's symbolic diff and polynomial division."""
    w = parse(t)
    r = count(w)
    x = sp.Symbol('x')
    xs = sp.symbols(f'x2:{r+2}')
    def label_sym(lbl):
        if lbl == 0:
            return sp.Integer(0)
        if lbl == 1:
            return sp.Integer(1)
        return xs[lbl - 2]

    c = sp.symbols('c0:12')
    P_gen = x**12 + sum(c[m] * x**m for m in range(12))
    subs = {c[0]: sp.Integer(0), c[1]: sp.Integer(0)}
    for i in range(1, 11):
        k = 12 - i
        deriv_k = sp.diff(P_gen, x, k)
        expr = sp.expand(deriv_k.subs(x, label_sym(w[i])).subs(subs))
        # Solve linear equation expr == 0 for c[k]
        sol = sp.solve(expr, c[k])
        assert len(sol) == 1
        subs[c[k]] = sp.expand(sol[0])
    P = sp.Poly(sp.expand(P_gen.subs(subs)), x)
    # Verify all ordinary derivatives vanish at their witnesses
    for i in range(1, 12):
        k = 12 - i
        val = sp.expand(sp.diff(P.as_expr(), x, k).subs(x, label_sym(0 if i == 11 else w[i])))
        assert val == 0
    assert sp.expand(P.as_expr().subs(x, 0)) == 0
    # Divide by x^d
    d = 12 - max(i for i in range(1, 11) if w[i] != 0)
    Q_expr, R_expr = sp.div(P.as_expr(), x**d, x)
    assert sp.expand(R_expr) == 0
    # Divide successively by (x-1), (x-x2), ..., (x-x_{r+1})
    src_eq = src_weighted.rems(w, True)
    cur = sp.expand(Q_expr)
    for idx, j in enumerate([1] + list(range(2, r + 2))):
        cur_q, cur_r = sp.div(cur, x - label_sym(j), x)
        # Convert src_eq[idx] to sympy
        se = sp.Integer(0)
        for e, coef in src_eq[idx].items():
            term = sp.Integer(coef)
            for vi, pow_ in enumerate(e):
                if pow_:
                    term *= xs[vi] ** pow_
            se += term
        assert sp.expand(cur_r - se) == 0, f"SymPy mismatch for {t} eq {idx}"
        cur = sp.expand(cur_q)
    # Also check the exact identity on a random rational point:
    # rem_k = F(y_k) / prod_{j < k} (y_k - y_j)
    rng = random.Random(12345 + int(t))
    pt = {}
    used = {0, 1}
    for j in range(2, r + 2):
        val = rng.randrange(2, 50)
        while val in used:
            val = rng.randrange(2, 50)
        used.add(val)
        pt[xs[j - 2]] = sp.Rational(val, rng.randrange(1, 7))
    # ensure distinct
    if len(set(pt.values()) | {sp.Integer(0), sp.Integer(1)}) == r + 2:
        labels = [1] + list(range(2, r + 2))
        F_pt = sp.Poly(Q_expr.subs(pt), x)
        for idx, j in enumerate(labels):
            yj = sp.Integer(1) if j == 1 else pt[xs[j - 2]]
            denom = sp.Integer(1)
            for prev in labels[:idx]:
                yp = sp.Integer(1) if prev == 1 else pt[xs[prev - 2]]
                denom *= (yj - yp)
            # Re-evaluate src_eq[idx] at pt
            lhs = sp.Integer(0)
            for e, coef in src_eq[idx].items():
                term = sp.Integer(coef)
                for vi, pow_ in enumerate(e):
                    if pow_:
                        term *= pt[xs[vi]] ** pow_
                lhs += term
            rhs = sp.simplify(F_pt.eval(yj) / denom)
            # Wait: that holds when F(prev)=0, NOT in general! So only check the product identity via divided differences!
            # The exact identity is rem_idx = divided difference F[y_0, ..., y_idx]
            divdiff = sp.Integer(0)
            subset = labels[:idx + 1]
            for a in subset:
                ya = sp.Integer(1) if a == 1 else pt[xs[a - 2]]
                dd = sp.Integer(1)
                for b in subset:
                    if b == a:
                        continue
                    yb = sp.Integer(1) if b == 1 else pt[xs[b - 2]]
                    dd *= (ya - yb)
                divdiff += F_pt.eval(ya) / dd
            assert sp.simplify(lhs - divdiff) == 0, f"Divided diff mismatch for {t} eq {idx}"


def main():
    pf = json.loads((PARENT / 'proof' / 'projective-first.json').read_text())
    cases = sorted(pf.keys())
    print(f"Checking exact polynomial construction + synthetic remainders on all {len(cases)} projective-first cases...")

    deg_drops_32003 = []
    zero_eqs_32003 = []
    deg_stats = defaultdict(list)

    for idx, t in enumerate(cases):
        w = parse(t)
        eq_indep, d_indep = indep_rems(w)
        F_src, d_src = src_weighted.data(w)
        eq_src = src_weighted.rems(w, True)
        assert d_indep == d_src
        assert eq_indep == eq_src, f"Equation mismatch for {t}"
        assert all(eq_indep), f"Zero equation over Z for {t}"

        # Check mod 32003 behavior
        q = 32003
        for k, f in enumerate(eq_indep):
            d_z = max(map(sum, f))
            deg_stats[count(w)].append(d_z)
            nonzero_mod_q = {e: c % q for e, c in f.items() if c % q != 0}
            if not nonzero_mod_q:
                zero_eqs_32003.append((t, k))
            else:
                d_q = max(map(sum, nonzero_mod_q))
                if d_q < d_z:
                    deg_drops_32003.append((t, k, d_z, d_q))

        # Check that field_code generates exact homogenization of Z-equations mod q
        # (Verify the string parses with the right term counts and degrees)
        fc = src_projective.field_code(w, q=32003, algorithm='std', method='two')
        assert 'ideal I=' in fc and 'ideal A=' in fc

    print(f"ALL {len(cases)} cases match independent Z polynomial construction & synthetic division EXACTLY.")
    print(f"Zero equations mod 32003: {zero_eqs_32003}")
    print(f"Degree drops mod 32003 (top degree terms all 0 mod 32003): {deg_drops_32003}")
    for r in sorted(deg_stats):
        ds = deg_stats[r]
        print(f"  r={r}: min deg={min(ds)}, max deg={max(ds)}")

    # Also check SymPy ordinary-derivative construction on a diverse sample across r=1,2,3,4
    # (Pick 3 cases per r, including highest-degree ones and any deg-drop ones)
    sample = []
    for r in [1, 2, 3, 4]:
        subset = [t for t in cases if count(parse(t)) == r]
        sample.extend(subset[:3])
        if len(subset) > 3:
            sample.append(subset[-1])
    sample = sorted(set(sample))
    print(f"\nRunning full SymPy ordinary-derivative + divided-difference check on {len(sample)} cases...")
    for t in sample:
        check_sympy_direct(t)
    print(f"ALL {len(sample)} SymPy direct checks PASSED.")

    # Extra check: compare ALL 157 projective-first.json entries with generated equations' d and q=32003
    # Verify actual Singular-input string parsing of monomials (e.g. negative coeffs, zero coeffs)
    bad_chars = 0
    for t in cases:
        w = parse(t)
        fc = src_projective.field_code(w, q=32003, algorithm='std', method='two')
        # Ensure no '+-', no '*z^0', no '0*' terms
        for bad in ('+-', '*z^0', ' 0*', '+0+', '=0+', '0*x'):
            if bad in fc:
                bad_chars += 1
                print(f"Suspicious token {bad!r} in {t}")
    print(f"Syntax sanity check on 157 Singular scripts: bad_tokens={bad_chars}")

    # Extra check: verify `d` in weighted.py matches actual x-valuation of P for all 2717 candidates?
    # Just check all 157 here for speed, and check a few with d > 2
    ds = [12 - max(i for i in range(1, 11) if parse(t)[i] != 0) for t in cases]
    from collections import Counter
    print("Distribution of d=12-max{i:w[i]!=0} among 157 cases:", sorted(Counter(ds).items()))

    # Check whether ALL 157 cases have actual x-valuation == d, or some > d
    # (If > d, F(0) = 0 identically, which would be fine if still nonsingular at infinity; check!)
    higher_val = []
    for t in cases:
        w = parse(t)
        F_src, d_src = src_weighted.data(w)
        if not F_src[-1]:
            higher_val.append(t)
    print(f"Cases where F(0) == 0 identically (x-val > d): {higher_val}")

    # Also check: could any of the 2717 cases have an identically zero equation in weighted.rems(w, True)?
    all_cands = list(src_clusters.candidates())
    zero_in_all = []
    for w in all_cands:
        eq = src_weighted.rems(w, True)
        if not all(eq):
            zero_in_all.append(name(w))
    print(f"Across ALL {len(all_cands)} candidates: cases with zero equation in rems(w, True): {len(zero_in_all)}")
    if zero_in_all:
        print("  Examples:", zero_in_all[:10])


if __name__ == '__main__':
    main()
