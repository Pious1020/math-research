"""Compare cubefind.c with a brute-force Python enumeration on random B (existence of a d-cube avoiding B)."""
import random, itertools, cegar
def brute(m, d, B):
    Bs = set(B)
    for t in itertools.combinations_with_replacement(range(1, m), d):
        ok = True
        for mask in range(1, 1 << d):
            s = sum(t[i] for i in range(d) if mask >> i & 1) % m
            if s in Bs: ok = False; break
        if ok: return True
    return False
rng = random.Random(7)
trials = agree = 0
for _ in range(300):
    m = rng.randint(10, 22); d = rng.choice([3, 4, 5])
    k = rng.randint(m // (d + 1), m // 2)
    B = {0} | set(rng.sample(range(1, m), k - 1))
    r1 = brute(m, d, B)
    c, st = cegar.find_cubes(m, d, B, maxout=1)
    r2 = len(c) > 0
    trials += 1; agree += (r1 == r2)
    assert r1 == r2, (m, d, sorted(B), r1, r2)
print("oracle agrees with brute force on", agree, "of", trials, "random instances")

# Part 2: every mask returned by the oracle is exactly Sigma*(t) of a real d-cube avoiding B (needed for row validity)
cache = {}
def all_masks(m, d):
    if (m, d) not in cache:
        S = set()
        for t in itertools.combinations_with_replacement(range(1, m), d):
            mask = 0
            for sub in range(1, 1 << d):
                mask |= 1 << (sum(t[i] for i in range(d) if sub >> i & 1) % m)
            S.add(mask)
        cache[(m, d)] = S
    return cache[(m, d)]
rng = random.Random(11)
checked = 0
for _ in range(120):
    m = rng.randint(10, 20); d = rng.choice([3, 4])
    k = rng.randint(2, max(2, m // 4))
    B = {0} | set(rng.sample(range(1, m), k - 1))
    bm = sum(1 << b for b in B)
    c, st = cegar.find_cubes(m, d, B, maxout=6, seed=rng.randint(1, 10**6))
    for v in c:
        assert v & bm == 0 and v in all_masks(m, d), (m, d, sorted(B), bin(v))
        checked += 1
print("returned cube masks audited:", checked, "- all are Sigma* of real cubes and disjoint from B")
