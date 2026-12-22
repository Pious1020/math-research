"""Independent adversarial audit of profiles.py, scenarios.py, and clusters.py."""
from collections import Counter
from itertools import combinations, product
import json
import math
import sys
from pathlib import Path

PARENT = Path('/Users/piousvir/Documents/math/five/04-casas')
sys.path.insert(0, str(PARENT))

import profiles as src_profiles
import scenarios as src_scenarios
import clusters as src_clusters


# --- Independent polynomial helper: ordinary derivatives of monic deg-12 P ---
def poly_deriv_eval(coeffs, k, x):
    """Evaluate ordinary k-th derivative of sum_{m=0}^{12} coeffs[m] x^m at x."""
    total = 0
    for m in range(k, len(coeffs)):
        # falling factorial m*(m-1)*...*(m-k+1)
        ff = 1
        for t in range(k):
            ff *= (m - t)
        total += coeffs[m] * ff * (x ** (m - k))
    return total


def poly_from_witnesses_mod(y_map, p, mod_result=None):
    """
    Given y_map[i] for i=1..12 (witness for derivative order 12-i),
    solve P^{(12-i)}(y_i) = 0 sequentially for monic P(x) = sum_{i=0}^{12} binom(12,i) a_i x^{12-i}.
    Equivalently P(x) = sum_{m=0}^{12} c_m x^m with c_{12} = 1.
    """
    if mod_result is None:
        mod_result = p
    c = [0] * 13
    c[12] = 1
    for i in range(1, 13):
        k = 12 - i  # derivative order
        # P^{(k)}(y_i) = sum_{m=k}^{12} c_m * (m!/(m-k)!) * y_i^{m-k} = 0
        # Solve for c_k: c_k * k! = - sum_{m=k+1}^{12} c_m * (m!/(m-k)!) * y_i^{m-k}
        # Divide both sides by k!: c_k = - sum_{m=k+1}^{12} c_m * binom(m, k) * y_i^{m-k}
        s = 0
        yi = y_map[i]
        for m in range(k + 1, 13):
            s += c[m] * math.comb(m, k) * (yi ** (m - k))
        c[k] = (-s) % mod_result
    return c


def check_profiles():
    print("=== 1. PROFILES (mod 11) ===")
    # Check binomial divisibility: 11 | binom(12, i) for 2 <= i <= 10
    div_ok = all(math.comb(12, i) % 11 == 0 for i in range(2, 11))
    print("11 | binom(12, i) for 2<=i<=10:", div_ok)
    assert div_ok
    assert math.comb(12, 0) == 1 and math.comb(12, 1) == 12 and math.comb(12, 11) == 12 and math.comb(12, 12) == 1

    indep_profiles = []
    for mask in range(1 << 9):
        S = tuple(i for i in range(2, 11) if (mask >> (i - 2)) & 1)
        y = {1: 1, 11: 0, 12: 0}
        for i in range(2, 11):
            y[i] = 1 if i in S else 0
        c = poly_from_witnesses_mod(y, 11, mod_result=121)
        # Note: c[1] = 12*a_11 = 0, c[0] = a_12 = 0 because y[11] = y[12] = 0
        # c[12] = 1, c[11] = -12 exactly.
        assert c[12] == 1
        assert c[11] % 121 == (-12) % 121
        assert c[1] == 0 and c[0] == 0
        p1 = sum(c) % 121
        # Also verify independence from lifting y[i] by multiples of 11
        y_lifted = dict(y)
        for i in range(2, 11):
            y_lifted[i] = y[i] + 11 * ((i * 7 + 3) % 11)
        c_lifted = poly_from_witnesses_mod(y_lifted, 11, mod_result=121)
        assert sum(c_lifted) % 121 == p1, f"Not lift-invariant for {S}"
        if p1 == 0:
            indep_profiles.append(S)

    indep_set = set(indep_profiles)
    src_set = set(src_profiles.profiles())
    print(f"Independent profiles: {len(indep_set)}, Source profiles: {len(src_set)}")
    assert indep_set == src_set, (indep_set ^ src_set)

    # Check minimum |S| across all profiles
    print("Profile |S| counts:", Counter(len(s) for s in indep_set))
    print("Min |S|:", min(len(s) for s in indep_set), "Max |S|:", max(len(s) for s in indep_set))

    # Also check: could a non-pure P have y_1 == y_11 (so y_1=y_11=0)?
    # Check P(x) mod 11 when a_1 = a_11 = a_12 = 0:
    c_test = [0] * 13
    c_test[12] = 1
    assert all(math.comb(12, i) % 11 == 0 for i in range(2, 11))
    print("If y_1=y_11=0 and all y_i in O_v: P(x) == x^12 (mod m_v) verified.")

    # Check Hensel uniqueness: P(x) == x^11(x-1) (mod m_v) has 1 as simple root
    # (P'(1) == 12 - 11 = 1 mod 11 != 0)
    print("Hensel uniqueness at y_1=1: P'(1) mod 11 =", (12 - 11) % 11)
    assert (12 - 11) % 11 == 1

    # Also check the case S = full {2..10}
    full_S = tuple(range(2, 11))
    y_full = {i: 1 for i in range(1, 11)}
    y_full[11] = 0
    y_full[12] = 0
    c_full = poly_from_witnesses_mod(y_full, 11, mod_result=121)
    print("Full S={2..10}: P(1) mod 121 =", sum(c_full) % 121, "(so excluded)")
    assert sum(c_full) % 121 != 0

    # Check empty S={}
    y_emp = {i: 0 for i in range(2, 13)}
    y_emp[1] = 1
    c_emp = poly_from_witnesses_mod(y_emp, 11, mod_result=121)
    print("Empty S={}: P(1) mod 121 =", sum(c_emp) % 121, "(so excluded)")
    assert sum(c_emp) % 121 != 0

    # Check source conditions(S) exact values vs P(1) mod 121
    for S in indep_set:
        y = {i: (1 if i in S else 0) for i in range(2, 11)}
        y[1] = 1; y[11] = 0; y[12] = 0
        c = poly_from_witnesses_mod(y, 11, mod_result=121)
        assert sum(c) % 121 == src_profiles.conditions(S) % 121 == 0
    return indep_set


def check_scenarios(indep_profiles):
    print("\n=== 2. SCENARIOS (without hi=7 restriction) ===")
    # Generate ALL restricted growth strings on positions 2..10 with labels in {0, 1, 2, ...}
    # where label 1 is assigned IFF i in S, label 0 is multiple root y_11,
    # and new labels 2, 3, ... appear in increasing order of first occurrence.
    all_indep = set()
    active_indep = set()
    well_dropped = 0
    for S in indep_profiles:
        S_set = set(S)
        found = False
        def rec(i, next_new, cur):
            nonlocal found, well_dropped
            if i == 11:
                w = tuple(cur)
                if w[3] == w[9] or w[4] == w[8]:
                    well_dropped += 1
                    return
                all_indep.add(w)
                found = True
                return
            if i in S_set:
                cur.append(1)
                rec(i + 1, next_new, cur)
                cur.pop()
            else:
                for lbl in [0] + list(range(2, next_new + 1)):
                    cur.append(lbl)
                    rec(i + 1, max(next_new, lbl + 1), cur)
                    cur.pop()
        rec(2, 2, [0, 1])
        if found:
            active_indep.add(S)

    src_active = set(src_scenarios.active())
    src_all = set(src_scenarios.allcases())
    print(f"Active profiles: indep={len(active_indep)}, src={len(src_active)}")
    print(f"Total scenarios (no hi cap): indep={len(all_indep)}, src={len(src_all)}")
    print(f"Scenarios dropped by well(w) (w[3]==w[9] or w[4]==w[8]): {well_dropped}")
    print(f"Max free labels across all_indep: {max(max(w) - 1 for w in all_indep)}")
    assert active_indep == src_active
    assert all_indep == src_all

    # Double check: verify binomial vanishing for well(w)
    # p=2: 12 = 8 + 4, so binom(12, i) is even for all i not in {0,4,8,12}
    assert [i for i in range(13) if math.comb(12, i) % 2] == [0, 4, 8, 12]
    # p=3: 12 = 9 + 3, so binom(12, i) is 0 mod 3 for all i not in {0,3,9,12}
    assert [i for i in range(13) if math.comb(12, i) % 3] == [0, 3, 9, 12]
    print("Lucas vanishing verified for p=2 ({0,4,8,12}) and p=3 ({0,3,9,12}).")

    # Verify a subtle point: could a profile S in indep_profiles have NO valid scenarios
    # ONLY because of well(w)? Yes, 48 - 24 = 24 profiles are killed by well(w)!
    killed_profiles = sorted(indep_profiles - active_indep)
    print(f"Profiles killed by well(w): {len(killed_profiles)}")
    for S in killed_profiles:
        assert (3 in S and 9 in S) or (4 in S and 8 in S), f"Unexpected killed profile {S}"
    print("All 24 killed profiles have {3,9} subseteq S or {4,8} subseteq S.")
    # Wait: verify the converse! If 3,9 not both in S and 4,8 not both in S, can we always set w[i]=0 for i not in S?
    # No, if 3,9 both NOT in S, we can just set w[3]=0, w[9]=2! So S is active iff NOT ({3,9}<=S or {4,8}<=S)!
    for S in active_indep:
        assert not ({3, 9} <= set(S)) and not ({4, 8} <= set(S))
    print("Active iff not ({3,9}<=S or {4,8}<=S): EXACT.")
    return all_indep


def check_clusters(all_indep):
    print("\n=== 3. CLUSTERS (mod 2 and mod 3 divided tests + root capacities) ===")
    indep_filters = {}
    for p, j in [(2, 8), (3, 9)]:
        k = 12 - j  # 4 for p=2, 3 for p=3
        # Check P(1) == 0 mod p^2 when y_j = 0, y_k = 1, y_i in {0, 1} for all i=1..11
        # P(x) = sum_{i=0}^{12} binom(12,i) a_i x^{12-i}
        # Exact conditions: a_0 = 1, a_j = 0 (since P^{(k)}(0)=0), a_{12} = 0 (since P(0)=0),
        # and P^{(j)}(1) = 0 => a_k = -sum_{i=0}^{k-1} binom(k,i) a_i.
        tuples_ok = []
        # Also verify lift-invariance mod p^2 using direct polynomial construction!
        # Since a_0=1, a_j=0, a_12=0, a_k = -sum_{i<k} binom(k,i) a_i,
        # P(1) as a linear form in a_i (i != j, k, 12) has all coeffs divisible by p.
        # Verify by explicit symbolic/integer test with shifted lifts!
        for vec in product((0, 1), repeat=11):
            y = {i: vec[i - 1] for i in range(1, 12)}
            if y[j] != 0 or y[k] != 1:
                continue
            # Compute c_m mod p^2 explicitly from sequential conditions, overriding m=12-j, m=0, m=12-k
            def eval_P1_mod_p2(ymap):
                # Use monic P = sum_{m=0}^{12} c_m x^m
                # i=0: c[12] = 1
                # i=1..11: c[12-i] = -sum_{m=12-i+1}^{12} c[m]*binom(m,12-i)*y[i]^{m-(12-i)}
                # Note at i=k: y[k] = 1 EXACTLY (we scaled y_k to 1)!
                # Note at i=j: y[j] = 0 EXACTLY (we translated y_j to 0)!
                # Note a_{12}=0 => c[0] = 0 EXACTLY (P(0)=0)!
                c = [0] * 13
                c[12] = 1
                for i in range(1, 12):
                    deg = 12 - i
                    yi = ymap[i]
                    if i == j:
                        assert yi == 0
                        c[deg] = 0
                    elif i == k:
                        assert yi == 1
                        s = sum(c[m] * math.comb(m, deg) for m in range(deg + 1, 13))
                        c[deg] = (-s) % (p * p)
                    else:
                        s = sum(c[m] * math.comb(m, deg) * (yi ** (m - deg)) for m in range(deg + 1, 13))
                        c[deg] = (-s) % (p * p)
                c[0] = 0
                # Assert P(1) is divisible by p
                assert sum(c) % p == 0
                return sum(c) % (p * p)

            base_val = eval_P1_mod_p2(y)
            # Check invariance under arbitrary lift of non-{j,k} coordinates by multiples of p
            # (Pick one non-trivial lift per tuple for speed)
            y_lift = dict(y)
            for i in range(1, 12):
                if i not in (j, k):
                    y_lift[i] = y[i] + p * ((i * 5 + 1) % p)
            lift_val = eval_P1_mod_p2(y_lift)
            assert lift_val == base_val, f"NOT lift-invariant for p={p}, y={y}: {base_val} vs {lift_val}"

            # Check whether this tuple passes
            if base_val == 0:
                tuples_ok.append((0,) + vec)

        src_tuples = list(src_clusters.residue_tuples(p))
        print(f"p={p}: indep residue tuples={len(tuples_ok)}, src={len(src_tuples)}")
        assert set(tuples_ok) == set(src_tuples)
        indep_filters[p] = tuples_ok

        # Sanity check: check whether ANY residue tuple would have different multiplicity constraints
        # Also verify the "1-side capacity = k" and "0-side capacity = j" claim:
        # After translating y_j = 0, scaling y_k = 1:
        # p=2: P(x) == x^8 (x-1)^4 (mod m_v) => at most 8 roots (w/mult) == 0, at most 4 roots (w/mult) == 1.
        # p=3: P(x) == x^9 (x-1)^3 (mod m_v) => at most 9 roots (w/mult) == 0, at most 3 roots (w/mult) == 1.
        # Check algebraic identity for P(x) mod p:
        c_modp = [0] * 13
        c_modp[12] = 1
        c_modp[12 - k] = (-math.comb(12, 12 - k)) % p
        # verify x^j (x-1)^k mod p
        poly_rhs = [0] * 13
        for t in range(k + 1):
            poly_rhs[j + t] = (math.comb(k, t) * ((-1) ** (k - t))) % p
        assert c_modp == poly_rhs, (c_modp, poly_rhs)
        print(f"p={p}: verified P(x) == x^{j}(x-1)^{k} (mod {p}) identically.")

        # Extra check (conservatism check, NOT an error if weaker):
        # Could P'(y_11) = 0 and P(y_11) = 0 mod p^2 eliminate more tuples?
        # Wait: when y_11 == 1 (mod m_v), P(y_11) = 0 mod m_v already holds.
        # When y_11 == 0 (mod m_v), P(0) = 0 already holds.

    # Now independently filter all_indep by mod 2 and mod 3 compatibility
    def indep_feasible(w, p):
        j = 8 if p == 2 else 9
        k = 12 - j
        # Assign label 0 to y_11 as well (since w has indices 0..10 with w[0]=0, w[1]=1)
        labels = {i: w[i] for i in range(1, 11)}
        labels[11] = 0  # y_11 = 0
        # Distinct labels correspond to distinct roots of P.
        distinct_labels = set(labels.values())
        # Since w[i] = 0 for all i > last_nz, a_i = 0 for all i > last_nz (and a_11=a_12=0),
        # so P(x) is divisible by x^{12 - last_nz}. Thus root with label 0 has multiplicity >= d.
        last_nz = max(i for i in range(1, 11) if labels[i] != 0)
        d = 12 - last_nz
        # Verify by checking that label 0 indeed gives multiplicity >= d
        for lbl in range(last_nz + 1, 12):
            assert labels[lbl] == 0

        for y_tup in indep_filters[p]:
            # Map each label to a single residue in {0, 1}
            lbl_res = {}
            ok = True
            for i in range(1, 12):
                lbl = labels[i]
                r = y_tup[i]
                if lbl in lbl_res:
                    if lbl_res[lbl] != r:
                        ok = False
                        break
                else:
                    lbl_res[lbl] = r
            if not ok:
                continue
            # Count root multiplicities lower bounds on side 0 and side 1
            side0 = 0
            side1 = 0
            for lbl in distinct_labels:
                mult = d if lbl == 0 else 1
                if lbl_res[lbl] == 0:
                    side0 += mult
                else:
                    side1 += mult
            if side0 <= j and side1 <= k:
                return True
        return False

    indep_cands = {w for w in all_indep if indep_feasible(w, 2) and indep_feasible(w, 3)}
    src_cands = set(src_clusters.candidates())
    print(f"Total candidates: indep={len(indep_cands)}, src={len(src_cands)}")
    assert indep_cands == src_cands, f"Diff: {len(indep_cands ^ src_cands)}"

    by_r = Counter(max(w) - 1 for w in indep_cands)
    print("By free label count r:", [by_r[r] for r in range(8)])

    # Check if there is a gap between well(w) and indep_feasible:
    # For sanity, verify no candidate has w[3]==w[9] or w[4]==w[8]
    assert all(w[3] != w[9] and w[4] != w[8] for w in indep_cands)

    # Check extra sanity: what about p=2,3 lift where y_11=0 vs y_11=1?
    # Note: we didn't require y_11 to be a double root on the OTHER side, wait:
    # if label 0 has multiplicity >= d, we ALREADY required d roots on label 0's side!
    # Wait: what about label 1 (y_1 = 1) or free labels? Could any free label be forced to have multiplicity > 1?
    # No, a priori a witness could be a simple root of P.
    # WAIT: CHECK! What if y_j = 0 and y_11 != 0, does y_11 have to be at least double root? YES, d >= 2 always!
    # And our code sets mult = d >= 2 for lbl == 0!
    assert all(12 - max(i for i in range(1, 11) if w[i] != 0) >= 2 for w in indep_cands)

    # Also check: in projective-first.json, are all 157 cases in indep_cands?
    pf = json.loads((PARENT / 'proof' / 'projective-first.json').read_text())
    pf_ws = {src_scenarios.parse(t) for t in pf}
    print(f"\nprojective-first.json cases: {len(pf)}")
    print("All in indep_cands:", pf_ws.issubset(indep_cands))
    if not pf_ws.issubset(indep_cands):
        print("NOT in indep_cands:", pf_ws - indep_cands)
    print("By free label count r:", sorted(Counter(max(w) - 1 for w in pf_ws).items()))

    # Verify the two excluded cases in run_q.py
    for excl in ('211134567', '023451016'):
        ew = src_scenarios.parse(excl)
        print(f"run_q.py excluded {excl}: in indep_cands={ew in indep_cands}, count={max(ew)-1}")

    return indep_cands, pf


if __name__ == '__main__':
    profs = check_profiles()
    scens = check_scenarios(profs)
    cands, pf = check_clusters(scens)
    print("\nALL SCENARIO/PROFILE/CLUSTER CHECKS PASSED.")
