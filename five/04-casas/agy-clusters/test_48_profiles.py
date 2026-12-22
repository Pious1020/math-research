"""Test all 48 mod-11 centroid profiles from ../profiles.py
for rigorous, formally safe incompatibilities!

Recall: for ANY degree-12 Casas-Alvero polynomial P over C with s_1 = 0, s_11 = 1
and v_11(s_k) >= 0 for all k:
  P(x) = x^11 (x - 1) mod m_11.
Since 1 is a SIMPLE root mod m_11, by Hensel's lemma P has a UNIQUE root equal to 1
in the residue class of 1 mod m_11!
Hence for S = {i in {2..10} : s_{12-i} = 1}:
  - S MUST be one of the 48 profiles in ../profiles.py!
  - For every i in S, s_{12-i} = 1 EXACTLY in C!
  - For every i not in S (in {2..10}), v_11(s_{12-i}) > 0 (near 0, NOT necessarily = 0)!
  - Also s_1 = 0, s_0 = 0, s_11 = 1 EXACTLY in C!
"""
import sys
from pathlib import Path
from math import comb
from itertools import product
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import profiles as prof


def get_allowed_3adic():
    """Return set of allowed 11-tuples (s1..s11 in {0,1}) for s3=0 in C, s9=1 in D."""
    allowed = set()
    for bits in product([0, 1], repeat=11):
        if bits[2] != 0 or bits[8] != 1:
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        t[12] = 0
        a = [1]
        for i in range(1, 13):
            ti = t[i]
            val = (-sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))) % 3
            a.append(val)
        if a[3] == 2 and a[9] == 0 and a[12] == 0 and (a[6] - a[10] - a[11] + 1) % 3 == 0:
            allowed.add(bits)
    return allowed


def compatible_2adic(ones):
    """Can all k in `ones` be equal to 1 (same root) in the 2-adic (8,4) partition
    A={s4, s10, ...}, B={s8, s2, ...}?
    This is possible iff `ones` does NOT hit both {4, 10} and {8, 2}."""
    A_req = {4, 10}
    B_req = {8, 2}
    return not (bool(ones & A_req) and bool(ones & B_req))


def compatible_3adic(ones, allowed_3):
    """Can all k in `ones` be equal to 1 (same root) in the 3-adic (9,3) partition?
    Either all k in `ones` map to 0 (in C), OR all k in `ones` map to 1 (in D)."""
    for val in (0, 1):
        if any(all(b[k - 1] == val for k in ones) for b in allowed_3):
            return True
    return False


def compatible_3adic_with_s1_zero(ones, allowed_3):
    """Stronger: all k in `ones` equal to 1 (same root r1) AND s_1 = 0 (another root r0, r0 != r1).
    In the 3-adic (9,3) partition:
      - Either r1 in C (val=0), r0 in D (b[0]=1)
      - Or r1 in C (val=0), r0 in C (b[0]=0)
      - Or r1 in D (val=1), r0 in C (b[0]=0)
      - Or r1 in D (val=1), r0 in D (b[0]=1)
    Wait: that's the same as compatible_3adic because r0 can be in either cluster!
    (We'll check r0 vs r1 separately when testing linear systems with v_3(r0-r1)=0.)"""
    return compatible_3adic(ones, allowed_3)


def check_linear_system_local_integrality(S, p, max_pow=2):
    """Check if the linear system over Z (from a_0=1, a_1=-1, a_11=a_12=0,
    D^[12-i]P(1)=0 for i in S, P(1)=0) has a solution with ALL a_j in Z_p!
    (Remember: valid ONLY under the assumption that no root has v_p(alpha) < 0,
     i.e., 0 and 1 are at maximal distance from each other.)
    """
    # Variables: a_2..a_10 (9 vars)
    # Build integer matrix A * x = b
    rows_A = []
    rows_b = []
    for i in S:
        row = [comb(i, j) if j <= i else 0 for j in range(2, 11)]
        rhs = -(comb(i, 0) * 1 + comb(i, 1) * (-1))
        rows_A.append(row)
        rows_b.append(rhs)
    # P(1) = 0
    row_p1 = [comb(12, j) for j in range(2, 11)]
    rhs_p1 = -(comb(12, 0) * 1 + comb(12, 1) * (-1))
    rows_A.append(row_p1)
    rows_b.append(rhs_p1)

    M = sp.Matrix(rows_A)
    b = sp.Matrix(rows_b)
    # Exact check over Z_p via Smith normal form!
    # A*x = b has a solution in Z_p iff for every row i of SNF (U*A*V = D),
    # v_p((U*b)_i) >= v_p(D_ii) (with v_p(0) = inf)!
    from sympy.matrices.normalforms import smith_normal_decomp
    D, U, V = smith_normal_decomp(M, domain=sp.ZZ)
    Ub = U * b
    def vp(n, p):
        n = int(n)
        if n == 0:
            return 10**9
        v = 0
        while n % p == 0:
            v += 1
            n //= p
        return v
    for r in range(D.rows):
        d = int(D[r, r]) if r < D.cols else 0
        ub = int(Ub[r, 0])
        if vp(ub, p) < vp(d, p):
            return False, (r, d, ub)
    return True, None


def main():
    all_S = list(prof.profiles())
    allowed_3 = get_allowed_3adic()
    print(f"Total profiles: {len(all_S)}")

    killed_2 = []
    killed_3 = []
    killed_2_or_3 = []
    survivors_uncond = []
    for S in all_S:
        ones = {11} | {12 - i for i in S}
        ok2 = compatible_2adic(ones)
        ok3 = compatible_3adic(ones, allowed_3)
        if not ok2:
            killed_2.append(S)
        if not ok3:
            killed_3.append(S)
        if not ok2 or not ok3:
            killed_2_or_3.append(S)
        else:
            survivors_uncond.append(S)

    print(f"\n=== UNCONDITIONAL OVER C (using ONLY Hensel s_k=1 for k in 12-S + {{11}}) ===")
    print(f"Killed by 2-adic {{4,10}} x {{8,2}}: {len(killed_2)} / 48")
    print(f"Killed by 3-adic (9,3) law:        {len(killed_3)} / 48")
    print(f"Killed by 2-adic OR 3-adic:        {len(killed_2_or_3)} / 48")
    print(f"Unconditional survivors:           {len(survivors_uncond)} / 48")
    print("\nKilled by 3-adic:")
    for S in killed_3:
        ones = sorted({11} | {12 - i for i in S})
        print(f"  S={str(S):28s} ones={ones}  (2-adic ok={compatible_2adic(set(ones))})")
    print("\nUnconditional survivors:")
    for S in survivors_uncond:
        ones = sorted({11} | {12 - i for i in S})
        print(f"  S={str(S):28s} ones={ones}")

    # Now check Z_p integrality of the linear system (CONDITIONAL on min_r v_p(alpha_r) = 0!)
    print("\n=== Z_p SOLVABILITY OF EXACT LINEAR SYSTEM (a_j in Z_p, conditional on v_p(alpha_r)>=0) ===")
    for p in [2, 3, 5, 7, 11]:
        ok_cnt = 0
        fail_S = []
        for S in survivors_uncond:
            ok, info = check_linear_system_local_integrality(S, p)
            if ok:
                ok_cnt += 1
            else:
                fail_S.append((S, info))
        print(f"  p={p:2d}: {ok_cnt} / {len(survivors_uncond)} solvable in Z_{p} (failed: {len(fail_S)})")
        for S, info in fail_S[:5]:
            print(f"    FAIL S={S}: snf_row={info}")

    # Also check ALL 48 profiles for Z_p solvability!
    print("\n=== Z_p SOLVABILITY ACROSS ALL 48 PROFILES ===")
    for p in [2, 3, 5, 7, 11]:
        fail_all = [S for S in all_S if not check_linear_system_local_integrality(S, p)[0]]
        print(f"  p={p:2d}: {48 - len(fail_all)} / 48 solvable in Z_{p} (failed: {len(fail_all)})")


if __name__ == '__main__':
    main()
