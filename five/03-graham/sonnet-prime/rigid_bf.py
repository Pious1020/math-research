#!/usr/bin/env python3
"""Brute-force check of the 4-element rigidity step.

Config for coprime a<b (both in window [H-g,H]): coprime x>y>=1, elements
{a x, b x, a y, b y} (scaling by t irrelevant) all distinct, all 6 pair heights <= H.
Claim A (user lemma): if (g+1)^2<=H (or g(g+1)<=H), no config exists.
Claim B (sharp): for g<(1-1/sqrt2)H, config exists  <=>  a or b is H-flexible, where
 t flexible <=> exists coprime u>v>=1, uv | t, t*u <= H*v.
"""
import sys
from math import gcd, isqrt


def height(p, q):
    return max(p, q) // gcd(p, q)


def config_exists(a, b, H):
    """return a witness (x,y) or None, by direct gcd computation."""
    for x in range(2, H + 1):
        for y in range(1, x):
            if gcd(x, y) != 1:
                continue
            e = [a * x, b * x, a * y, b * y]
            if len(set(e)) < 4:
                continue
            ok = True
            for i in range(4):
                for j in range(i + 1, 4):
                    if height(e[i], e[j]) > H:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return (x, y)
    return None


def flexible(t, H):
    # exists coprime u>v>=1, uv | t, t*u <= H*v
    v = 1
    while v * (v + 1) <= t:
        if t % v == 0:
            r = t // v
            u = v + 1
            while u * v <= t and t * u <= H * v:
                if gcd(u, v) == 1 and r % u == 0:
                    return (u, v)
                u += 1
        v += 1
    return None


def main():
    Hmax = int(sys.argv[1]) if len(sys.argv) > 1 else 90
    bad_A = bad_B = 0
    tested = 0
    nflex_types = 0
    for H in range(4, Hmax + 1):
        gmax = int((1 - 2 ** -0.5) * H - 1e-9)  # strict: g < 0.2929 H
        for g in range(0, gmax + 1):
            lo = H - g
            for a in range(lo, H + 1):
                for b in range(a + 1, H + 1):
                    if gcd(a, b) != 1:
                        continue
                    tested += 1
                    cfg = config_exists(a, b, H)
                    fl = flexible(a, H) or flexible(b, H)
                    # window-restricted: only count when a,b in [H-g,H] (they are)
                    if cfg is not None:
                        nflex_types += 1
                    if (g + 1) ** 2 <= H and cfg is not None:
                        bad_A += 1
                        print("CLAIM A FAIL", H, g, a, b, cfg)
                    if (cfg is not None) != (fl is not None):
                        bad_B += 1
                        print("CLAIM B FAIL", H, g, a, b, cfg, fl)
    print("tested (H,g,a,b):", tested, " configs found:", nflex_types,
          " A-fail:", bad_A, " B-fail:", bad_B)


if __name__ == "__main__":
    main()
