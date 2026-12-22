#!/usr/bin/env python3
"""H5 test: map phi_v : A -> A | N[v] on F_notv = {A in F: v not in A}, into F_v = {A in F: v in A}.
Is phi_v injective always?  surjective iff v simplicial?   (n=6..10 random, exact family sets)"""
import json, sys
import union_search as U
res = {"tested": 0, "inj_fail": 0, "simp_surj_fail": 0, "nonsimp_surj_ok": 0, "nonsimp": 0, "simp": 0, "examples": []}
for n in (6, 7, 8, 9, 10):
    for g in U.GENS:
        for idx in range(120):
            N = U.make(g, n, 9, idx)
            fam = {0}
            for S in range(1, 1 << n):
                a = 0
                for i in U.bits(S): a |= N[i]
                fam.add(a)
            nc = U.nonclique_mask(N)
            for v in U.bits(nc):
                Fn = [A for A in fam if not A >> v & 1]; Fv = {A for A in fam if A >> v & 1}
                img = {A | N[v] for A in Fn}
                assert img <= Fv
                res["tested"] += 1
                inj = len(img) == len(Fn); res["inj_fail"] += not inj
                simp = all((N[w] & N[v]) == N[v] for w in U.bits(N[v]))
                surj = img == Fv
                if simp:
                    res["simp"] += 1; res["simp_surj_fail"] += not surj
                else:
                    res["nonsimp"] += 1; res["nonsimp_surj_ok"] += surj
                    if surj and len(res["examples"]) < 3: res["examples"].append((g, n, idx, v))
print(json.dumps(res))
json.dump(res, open("data/mechanism-H5.json", "w"), indent=1)
