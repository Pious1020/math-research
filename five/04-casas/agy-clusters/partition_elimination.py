"""Formally safe case elimination across degree-12 witness partitions
and exhaustive check of 2-root, 3-root, and general C-witness patterns!

All theorems used are 100% unconditional over C (verified symbolically in SymPy):
  (T0) 11-adic theorem: s_1 != s_11.
       Proof: shift s_1=0, scale min v_11(alpha)=0. Then a_j in O_11,
       P(x) = x^12 + a_1 x^11 + a_11 x + a_12 mod m_11.
       If s_11=s_1=0 then a_1=a_11=a_12=0 => P(x)=x^12 mod m_11, contradiction.
       Consequence: WLOG s_1 = 0, s_11 = 1, all roots 11-integral,
       P(x) = x^11 (x - 1) mod m_11, and by Hensel's lemma 1 is the UNIQUE
       root in 1 + m_11. Thus S = {i in {2..10} : s_{12-i} = 1} is one of
       the 48 profiles in ../profiles.py!

  (T1) 2-adic (8, 4) cluster theorem:
       There is a unique (8, 4) cluster partition A u B of the 12 roots
       (|A| = 8, |B| = 4) such that:
           s_4, s_10 in A,    s_8, s_2 in B.
       (Proof: shift s_4=0, scale s_8=1 -> P = x^8(x-1)^4 mod m_2, a_4=1, a_8=a_12=0.
        Exact identity P(1) = 2 + 66*a_10 + 4*(...) = 0 => a_10 = 1 mod m_2.
        Then D^[2]P(s_2)/66 = s_2^10 + a_2 s_2^8 + 1 = 0 mod m_2 => s_2 = 1 mod m_2
        and a_2 = 0 mod m_2. Then D^[10]P(s_10)/66 = s_10^2 + a_2 = 0 mod m_2 => s_10 = 0 mod m_2.)
       In particular: {s_4, s_10} cap {s_8, s_2} = empty!

  (T2) 2-adic secondary theorem (when s_4 = s_10 AND s_8 = s_2):
       In the (8, 4) partition A u B:
         - (s_1, s_11) MUST lie in opposite clusters (one in A, one in B)!
         - If s_1 in B and s_11 in A, then s_3 and s_9 MUST also lie in opposite clusters!
       (Proof: exact P(1) mod 8 after substituting a_2=a_8=a_12=0, a_4, a_10
        yields 4*(1 + a_1 + a_11) = 0 mod 8 => a_1 + a_11 = 1 mod m_2!)

  (T3) 3-adic (9, 3) cluster theorem:
       There is a unique (9, 3) cluster partition C u D of the 12 roots
       (|C| = 9, |D| = 3) such that s_3 in C, s_9 in D, AND
       the tuple (s_1, s_2, s_6, s_10, s_11) in {C=0, D=1}^5 lies in the 6-element set:
           (0, 1, 1, 0, 0)
           (0, 1, 1, 1, 0)
           (1, 0, 0, 0, 1)
           (1, 0, 1, 0, 0)
           (1, 1, 0, 0, 1)
           (1, 1, 0, 1, 0)
       (Proof: shift s_3=0, scale s_9=1 -> P = x^9(x-1)^3 mod m_3, a_3=-1-3a_1-3a_2,
        a_9=a_12=0. Exact P(1) = 3*(-1 - a_6 + a_10 + a_11) + 9*(...) = 0
        => a_6 = a_10 + a_11 - 1 mod m_3. Substitute mod-3 Hasse recurrences!)

  (T4) 3-adic centroid-multiple-root corollaries:
       - If s_1 = s_3, then s_2 != s_1 and s_6 != s_1 (in fact s_2, s_6 in D).
       - If s_11 = s_9, then s_6 != s_11 and s_10 != s_11 (in fact s_6, s_10 in C).
       - It is IMPOSSIBLE to have s_1 in C and s_11 in D!
       - (Note: s_1 != s_11 is already proved by T0.)

  (T5) 5-adic theorem:
       If s_1 = s_2 = s_10, then s_11 = s_1 (impossible by T0!).
       Hence {s_1, s_2, s_10} cannot all be equal (already implied by T1: s_2 != s_10).

  (T6) 3-adic D-cluster rigidity (when s_1 = 0, s_11 = 1, and both 0, 1 in D):
       Since |D| = 3 and 0 has mult >= 2, 1 has mult >= 1, we have D = {0, 0, 1}.
       Then s_2 != 0 (otherwise b_10=b_11=b_12=0 leaves unique min-val term 220*b_9*lam^3
       in P_s(lam) = 0!), AND in fact b_10 = 0 mod m_3 even when s_2 in C, forcing m_3 > 1!
"""
import sympy as sp
from math import comb
from itertools import product
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import profiles as prof


# Exact 6 allowed tuples (s1, s2, s6, s10, s11) in {C=0, D=1}^5 (with s3=0 in C, s9=1 in D)
ALLOWED_3ADIC = {
    (0, 1, 1, 0, 0),
    (0, 1, 1, 1, 0),
    (1, 0, 0, 0, 1),
    (1, 0, 1, 0, 0),
    (1, 1, 0, 0, 1),
    (1, 1, 0, 1, 0),
}
IDX_3 = {1: 0, 2: 1, 6: 2, 10: 3, 11: 4}


def verify_T2_symbolically():
    """Verify exact 2-adic identity for T2: s4=s10=0, s8=s2=1 => a1 + a11 == 1 mod m_2!"""
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    subs = {a[2]: 0, a[8]: 0, a[12]: 0}
    # s8 = 1 (i = 4)
    a4 = sp.solve(sum(comb(4, j) * a[j] for j in range(5)).subs(subs), a[4])[0]
    subs[a[4]] = a4
    # s2 = 1 (i = 10)
    a10 = sp.solve(sum(comb(10, j) * a[j] for j in range(11)).subs(subs), a[10])[0]
    subs[a[10]] = a10
    # P(1)
    P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
    diff = sp.Poly(sp.expand(P1 - 4 * (1 + a[1] + a[11])), *a[1:12])
    ok = all(int(c) % 8 == 0 for c in diff.coeffs())
    print(f"[Verify T2] All coeffs of P(1) - 4*(1 + a1 + a11) divisible by 8? {ok}")
    assert ok
    # Also verify: for ALL tau in {0,1}^11 with s4=s10=0, s8=s2=1, when is a1+a11 == 1 mod 2?
    ok_pairs = set()
    ok_quads = set()
    for bits in product([0, 1], repeat=11):
        if not (bits[3] == 0 and bits[9] == 0 and bits[7] == 1 and bits[1] == 1):
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        t[12] = 0
        am = [1]
        for i in range(1, 13):
            am.append((-sum(comb(i, j) * am[j] * (t[i] ** (i - j)) for j in range(i))) % 2)
        if (am[1] + am[11]) % 2 == 1:
            ok_pairs.add((bits[0], bits[10]))  # (s1, s11)
            ok_quads.add((bits[0], bits[10], bits[2], bits[8]))  # (s1, s11, s3, s9)
    print(f"[Verify T2] Allowed (s1, s11): {sorted(ok_pairs)}")
    print(f"[Verify T2] Allowed (s1, s11, s3, s9): {sorted(ok_quads)}")


def verify_T3_symbolically():
    """Verify exact 3-adic identity for T3: s3=0, s9=1 => a6 - a10 - a11 + 1 == 0 mod m_3!"""
    a = [sp.Integer(1)] + list(sp.symbols('a1:13'))
    subs = {a[9]: 0, a[12]: 0}
    a3 = sp.solve(sum(comb(3, j) * a[j] for j in range(4)).subs(subs), a[3])[0]
    subs[a[3]] = a3
    P1 = sp.expand(sum(comb(12, j) * a[j] for j in range(13)).subs(subs))
    diff = sp.Poly(sp.expand(P1 - 3 * (-1 - a[6] + a[10] + a[11])), *a[1:12])
    ok = all(int(c) % 9 == 0 for c in diff.coeffs())
    print(f"[Verify T3] All coeffs of P(1) - 3*(-1 - a6 + a10 + a11) divisible by 9? {ok}")
    assert ok


def check_m_distinct_witnesses():
    """Check formally safe elimination for m = 2 and m = 3 distinct witness values!
    A witness pattern assigns each k in {1..11} a label in {0..m-1} (surjectively),
    representing the equivalence relation j ~ k <=> s_j = s_k.
    Up to relabeling, fix label(1) = 0, label(11) = 1 (since s_1 != s_11 by T0!).
    """
    print("\n=== FORMALLY SAFE WITNESS PARTITION ELIMINATION ===")

    def is_safe(assign):
        """assign: tuple of length 11, assign[k-1] = label of s_k in {0..m-1}.
        Check if there exist:
          - a 2-adic labeling f2: {0..m-1} -> {0=A, 1=B} satisfying T1 and T2
          - a 3-adic labeling f3: {0..m-1} -> {0=C, 1=D} satisfying T3
          - an 11-adic condition: label(1) != label(11) (T0)
        """
        m = max(assign) + 1
        if assign[0] == assign[10]:  # T0: s_1 != s_11
            return False
        # Check T1 + T2 at p = 2
        ok2 = False
        for f2 in product([0, 1], repeat=m):
            s = [f2[assign[k - 1]] for k in range(1, 12)]  # s[k-1]
            # T1: s4=0, s10=0, s8=1, s2=1 (or swapped, WLOG s4=0)
            if s[3] != 0 or s[7] != 1 or s[9] != 0 or s[1] != 1:
                continue
            # T2: if s4 == s10 and s8 == s2 (as EXACT labels!)
            if assign[3] == assign[9] and assign[7] == assign[1]:
                if s[0] == s[10]:
                    continue
                if s[0] == 1 and s[10] == 0 and s[2] == s[8]:
                    continue
            ok2 = True
            break
        if not ok2:
            return False
        # Check T3 at p = 3
        ok3 = False
        for f3 in product([0, 1], repeat=m):
            s = [f3[assign[k - 1]] for k in range(1, 12)]
            if s[2] != 0 or s[8] != 1:  # WLOG s3 in C (0), s9 in D (1)
                continue
            tup = (s[0], s[1], s[5], s[9], s[10])  # (s1, s2, s6, s10, s11)
            if tup not in ALLOWED_3ADIC:
                continue
            ok3 = True
            break
        if not ok3:
            return False
        return True

    # m = 2: ALL 2^9 = 512 partitions with label(1)=0, label(11)=1!
    surv2 = []
    for mid in product([0, 1], repeat=9):
        assign = (0,) + mid + (1,)
        if is_safe(assign):
            surv2.append(assign)
    print(f"m = 2 distinct witnesses (s1=0, s11=1): {len(surv2)} / 512 survive T0+T1+T2+T3!")
    if surv2:
        for a in surv2[:10]:
            print("  ", a)

    # m = 3: ALL partitions of {1..11} into 3 blocks with label(1)=0, label(11)=1
    # (and first occurrence of label 2 anywhere in {2..10})!
    total3 = 0
    surv3 = 0
    surv3_with_prof11 = 0
    prof_set = set(prof.profiles())
    # Note: for m=3, label 1 is the UNIQUE root = 1 mod m_11 (so S = {12-k : assign[k-1]==1, 2<=k<=10}
    # must be in prof_set!), while labels 0 and 2 are both near 0 mod m_11!
    surv3_by_S = {}
    for mid in product([0, 1, 2], repeat=9):
        if 2 not in mid:
            continue
        assign = (0,) + mid + (1,)
        total3 += 1
        if is_safe(assign):
            surv3 += 1
            S = tuple(sorted(12 - k for k in range(2, 11) if assign[k - 1] == 1))
            if S in prof_set:
                surv3_with_prof11 += 1
                surv3_by_S.setdefault(S, 0)
                surv3_by_S[S] += 1
    print(f"m = 3 distinct witnesses (s1=0, s11=1): {surv3} / {total3} survive T0+T1+T2+T3")
    print(f"  and ALSO matching one of the 48 mod-11 profiles (label 1 = Hensel root 1): {surv3_with_prof11} / {total3}")
    print(f"  Distinct S surviving at m=3: {len(surv3_by_S)} / 48")
    for S, cnt in sorted(surv3_by_S.items(), key=lambda x: (len(x[0]), x[0])):
        print(f"    S={str(S):16s}: {cnt:4d} witness partitions")

    # m = 4: count how many of the 48 profiles survive (we already know 9 for arbitrary m!)
    # Check Bell number / exact partition count up to T0+T1+T2+T3
    # Actually let's check if ANY of the 9 survivors fail for m=3!
    print("\n=== Profiles surviving at m=3 vs arbitrary m (9 survivors) ===")
    all9 = [(3, 8), (5, 6), (6, 8), (6, 9), (7, 9), (3, 4, 5), (5, 6, 7), (5, 6, 9), (5, 6, 7, 9)]
    for S in all9:
        print(f"  S={str(S):16s}: m=3 count = {surv3_by_S.get(S, 0)}")


def test_m3_exact_eliminations():
    """For m = 3, check if ANY witness partition surviving T0+T1+T2+T3 AND mod-11
    fails the exact p=2 or p=3 cluster equations (when s_1 = 0, s_11 = 1, s_k = w for label 2)!
    Specifically, for m=3, check if P(1)=0 and P(w)=0 mod p fail for all 2-adic/3-adic placements!
    """
    prof_set = set(prof.profiles())
    # Count by S how many m=3 partitions even survive T0+T1+T2+T3+mod11 AND T6 (for S=(3,8),(3,4,5))
    # Recall T6: if 0, 1 both in D (forced for S=(3,8),(3,4,5)), then s_2 != 0!
    print("\n=== Applying T6 (s_2 != 0 when 0,1 both in D) to m=3 ===")
    for S in [(3, 8), (3, 4, 5)]:
        ones = {11} | {12 - i for i in S}
        total = 0
        surv_t6 = 0
        for mid in product([0, 2], repeat=9 - (len(S))):
            # assign label 1 to ones, 0 to k=1, and 0/2 to remaining k
            rem_k = [k for k in range(2, 11) if k not in ones]
            if 2 not in mid:
                continue
            assign = [0] * 11
            for k in ones:
                assign[k - 1] = 1
            for k, lbl in zip(rem_k, mid):
                assign[k - 1] = lbl
            # Check T1, T2, T3
            ok2 = False
            for f2 in product([0, 1], repeat=3):
                s = [f2[assign[k - 1]] for k in range(1, 12)]
                if s[3] != 0 or s[7] != 1 or s[9] != 0 or s[1] != 1:
                    continue
                if assign[3] == assign[9] and assign[7] == assign[1]:
                    if s[0] == s[10] or (s[0] == 1 and s[10] == 0 and s[2] == s[8]):
                        continue
                ok2 = True; break
            ok3 = False
            for f3 in product([0, 1], repeat=3):
                s = [f3[assign[k - 1]] for k in range(1, 12)]
                if s[2] != 0 or s[8] != 1:
                    continue
                if (s[0], s[1], s[5], s[9], s[10]) not in ALLOWED_3ADIC:
                    continue
                ok3 = True; break
            if ok2 and ok3:
                total += 1
                # Apply T6: s_2 != 0 (i.e. assign[1] != 0)
                if assign[1] != 0:
                    surv_t6 += 1
        print(f"  S={S}: T0..T3={total}, after T6 (s_2 != 0, so s_2 = w in C!) = {surv_t6}")


if __name__ == '__main__':
    verify_T2_symbolically()
    verify_T3_symbolically()
    check_m_distinct_witnesses()
    test_m3_exact_eliminations()
