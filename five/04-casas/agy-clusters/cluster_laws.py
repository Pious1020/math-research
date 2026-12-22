"""Enumerate ALL unconditional C_2 and C_3 cluster constraints on (s_1,...,s_11)
for ANY degree-12 Casas-Alvero polynomial over C!

Important: at p=2, after shifting s4=0 and scaling s8=1,
  P(x) = x^8 (x - 1)^4 mod m_2,
so EVERY root (and hence EVERY s_k) lies in {0, 1} mod m_2.
We ONLY use congruences that hold unconditionally for arbitrary v_2(s_k - tau_k) > 0!
(NO assumption that s_k is congruent to 0 or 1 mod 4 or mod 8!)

Similarly, at p=3, after shifting s3=0 and scaling s9=1,
  P(x) = x^9 (x - 1)^3 mod m_3,
so EVERY root (and hence EVERY s_k) lies in {0, 1} mod m_3.
"""
from math import comb
from itertools import product


def check_unconditional_2adic():
    """Find all tau in {0,1}^11 (tau[k] = s_k mod m_2, k=1..11)
    with tau[4]=0, tau[8]=1 that satisfy:
      - divided Hasse recurrence mod m_2 (giving a_i mod m_2 for all i)
      - P(1) = 0 mod 4  (using exact a_4 = -1 - 4a_1 - 6a_2 - 4a_3 + O(m_2^?))
      WAIT: CAREFUL!
      In a_4 = -(1 + 4a_1 s_8^3 + 6a_2 s_8^2 + 4a_3 s_8), we normalized s_8 = 1 EXACTLY!
      So a_4 = -1 - 4a_1 - 6a_2 - 4a_3 is EXACT!
      And a_8 = 0, a_12 = 0 are EXACT (since s_4 = 0, s_0 = 0)!
      And P(1) = 0 is EXACT (since s_8 = 1 is a root of P)!
      Therefore P(1) - (2 + 66*a_10) = 4*(...) is EXACT, so v_2(a_10 - 1) >= 1!
      Hence a_10 = 1 mod m_2 IS 100% UNCONDITIONAL!
    """
    valid = []
    for bits in product([0, 1], repeat=11):
        # bits[k-1] = tau_k (s_k mod m_2)
        if bits[3] != 0 or bits[7] != 1:  # s4=0, s8=1
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        t[12] = 0
        # Compute a_i mod 2
        a = [1]
        for i in range(1, 13):
            ti = t[i]
            val = (-sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))) % 2
            a.append(val)
        # Check exact known unconditional congruences:
        # a_4 == 1, a_8 == 0, a_12 == 0, and a_10 == 1 mod 2!
        if a[4] == 1 and a[8] == 0 and a[12] == 0 and a[10] == 1:
            valid.append((bits, a))
    print(f"2-adic unconditional survivors (s4=0, s8=1): {len(valid)} / 512")
    # Find which bits/relations are forced!
    for k in range(1, 12):
        vals = set(b[k - 1] for b, _ in valid)
        if len(vals) == 1:
            print(f"  FORCED: s_{k} = {vals.pop()} mod m_2")
    # Check pairwise forced relations
    for k1 in range(1, 12):
        for k2 in range(k1 + 1, 12):
            pairs = set((b[k1 - 1], b[k2 - 1]) for b, _ in valid)
            if len(pairs) < 4:
                print(f"  PAIR (s_{k1}, s_{k2}) allowed: {sorted(pairs)}")
    # Check forced a_i mod 2
    for i in range(1, 13):
        vals = set(a[i] for _, a in valid)
        if len(vals) == 1:
            print(f"  FORCED: a_{i} = {vals.pop()} mod m_2")
    return valid


def check_unconditional_3adic():
    """Find all tau in {0,1}^11 (tau[k] = s_k mod m_3, k=1..11)
    with tau[3]=0, tau[9]=1 that satisfy:
      - divided Hasse recurrence mod m_3 (giving a_i mod m_3 for all i)
      - P(1) = 0 mod 9 (exact since s_3=0, s_9=1, s_0=0 are exact!)
        => a_6 - a_10 - a_11 + 1 == 0 mod m_3!
    """
    valid = []
    for bits in product([0, 1], repeat=11):
        if bits[2] != 0 or bits[8] != 1:  # s3=0, s9=1
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        t[12] = 0
        a = [1]
        for i in range(1, 13):
            ti = t[i]
            val = (-sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))) % 3
            a.append(val)
        if a[3] == 2 and a[9] == 0 and a[12] == 0 and (a[6] - a[10] - a[11] + 1) % 3 == 0:
            valid.append((bits, a))
    print(f"\n3-adic unconditional survivors (s3=0, s9=1): {len(valid)} / 512")
    for k in range(1, 12):
        vals = set(b[k - 1] for b, _ in valid)
        if len(vals) == 1:
            print(f"  FORCED: s_{k} = {vals.pop()} mod m_3")
    # Check small subsets (pairs, triples) of (s1, s2, s6, s10, s11)
    rel = [1, 2, 6, 10, 11]
    proj = sorted(set(tuple(b[k - 1] for k in rel) for b, _ in valid))
    print(f"  Projection on (s1, s2, s6, s10, s11): {len(proj)} / 32 allowed:")
    for p in proj:
        print(f"    s1={p[0]}, s2={p[1]}, s6={p[2]}, s10={p[3]}, s11={p[4]}")
    print(f"  FORBIDDEN on (s1, s2, s6, s10, s11): {32 - len(proj)} / 32:")
    for p in product([0, 1], repeat=5):
        if p not in proj:
            print(f"    s1={p[0]}, s2={p[1]}, s6={p[2]}, s10={p[3]}, s11={p[4]}")
    # Also check forced a_i mod 3
    for i in range(1, 13):
        vals = set(a[i] for _, a in valid)
        if len(vals) == 1:
            print(f"  FORCED: a_{i} = {vals.pop()} mod m_3")
    return valid


def check_exact_binary_3adic():
    """For EXACT binary patterns t_i in {0,1} (2-root witness patterns), check mod 3^k."""
    print("\n=== Exact binary 2-root patterns at p=3 ===")
    for (s3, s9) in [(0, 1), (1, 0)]:
        print(f"Case s3={s3}, s9={s9}:")
        for pw in [1, 2, 3, 4, 5, 6]:
            M = 3 ** pw
            surv = []
            for bits in product([0, 1], repeat=11):
                if bits[2] != s3 or bits[8] != s9:
                    continue
                t = {12 - k: bits[k - 1] for k in range(1, 12)}
                a = [1]
                for i in range(1, 12):
                    ti = t[i]
                    val = (-sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))) % M
                    a.append(val)
                a.append(0)
                p1 = sum(comb(12, j) * a[j] for j in range(13)) % M
                if p1 == 0:
                    surv.append(bits)
            print(f"  mod 3^{pw}: {len(surv)} / 512")


def check_exact_binary_all_primes():
    """For EXACT binary 2-root witness patterns with s1=0, s11=1,
    combine p=2, 3, 5, 7, 11, 13!"""
    print("\n=== ALL 512 exact binary 2-root witness patterns (s1=0, s11=1) ===")
    all_pats = []
    for bits in product([0, 1], repeat=11):
        if bits[0] != 0 or bits[10] != 1:
            continue
        t = {12 - k: bits[k - 1] for k in range(1, 12)}
        a = [1]
        for i in range(1, 12):
            ti = t[i]
            val = -sum(comb(i, j) * a[j] * (ti ** (i - j)) for j in range(i))
            a.append(val)
        a.append(0)
        p1 = sum(comb(12, j) * a[j] for j in range(13))
        all_pats.append((bits, p1))
    print(f"Total: {len(all_pats)}, exact P(1)==0: {sum(1 for _, p1 in all_pats if p1 == 0)}")
    # Note: for ANY 2-root pattern, s_k in {0,1} satisfies P(1)=0 mod p^m for EVERY prime power p^m!
    # Also check: what about our 48 mod-11 profiles?
    # Note: P(1) == 0 mod 121 is ALREADY the 48 profiles!
    surv11 = [(b, p1) for b, p1 in all_pats if p1 % 121 == 0]
    print(f"mod 11^2: {len(surv11)}")
    surv11_2 = [(b, p1) for b, p1 in surv11 if p1 % 2 == 0]
    print(f"mod 11^2 & mod 2: {len(surv11_2)}")
    surv11_2_4 = [(b, p1) for b, p1 in surv11 if p1 % 4 == 0]
    print(f"mod 11^2 & mod 4: {len(surv11_2_4)}")
    surv11_3_9 = [(b, p1) for b, p1 in surv11 if p1 % 9 == 0]
    print(f"mod 11^2 & mod 9: {len(surv11_3_9)}")
    surv_2_3 = [(b, p1) for b, p1 in surv11 if p1 % 4 == 0 and p1 % 9 == 0]
    print(f"mod 11^2 & mod 4 & mod 9: {len(surv_2_3)}")
    for b, p1 in surv_2_3:
        print(" ", ''.join(map(str, b)), p1)


if __name__ == '__main__':
    check_unconditional_2adic()
    check_unconditional_3adic()
    check_exact_binary_3adic()
    check_exact_binary_all_primes()
