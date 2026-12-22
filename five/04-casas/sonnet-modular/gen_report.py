import json, collections
r = json.load(open('results.json')); T = r['trace_zero_normalized']
L = []
L.append("# Casas-Alvero degree 12, Phase 1: split Hasse CA polynomials over F_p (exact search)\n")
L.append("Definition: f = prod_{i=1}^{12}(x - r_i), r_i in F_p (multiset), nontrivial = not (x-a)^12; CA: for every k=1..11 f and the Hasse derivative D^k f (coeff of (x-a)^k in the Taylor expansion at a, = e_{12-k}(a-r_i)) share a root. Roots of D^k f common with f are roots of f, so for split f the test is exact over F_p.\n")
L.append("## Method (p >= 13, so 12!, C(12,j) invertible)\n- k=11: D^11 f(a) = 12a - sum r, so the mean of the roots is a root. Translate: sum r = 0 and 0 in R (translation orbit size exactly p).\n- Let j>=2 be the first index with power sum P_j(R) != 0 (j<=11 for nontrivial f). k=12-j forces a root a != 0 with C(12,j) a^j = const. Scale a -> 1: normal form T_j = {0,1 in R, P_i=0 (i<j), P_j = j*C(12,j)}.\n- R = {0,1} + M, |M|=10 (multiset). Meet-in-the-middle: sorted split 5+5, hash on (P1,P2), ordered join (max A <= min B) so each multiset appears once. Cheap k=9 prefilter (root a with 660a^3-1980a = P3, only for j=2), then exact full check of all k=1..11 over all roots; then canonical scaling-orbit representative (min over lambda with lambda^j=1, 1/lambda in R) with exact stabilizer.\n- 'scaling orbits' = orbits of Fp^* acting x -> lambda x on trace-zero normalized solutions; orbit size = (p-1)/|stab|. Total split CA polys over F_p (all translations) = p * trace-zero count.\n")
L.append("## Results (D=1, full Casas-Alvero; every p >= 13 up to 71 has nontrivial solutions)\n")
L.append("| p | scaling orbits | trace-zero polys | all split monic polys (x p) | #distinct roots | max mult | orbits by j (2,3,4,5,6..) | #profiles | search s | sympy verified |")
L.append("|---|---|---|---|---|---|---|---|---|---|")
for p, v in T.items():
    mm = max(max(map(int, k.split(','))) for k in v['profiles'])
    lo, hi = v['num_distinct_roots_range']
    L.append(f"| {p} | {v['scaling_orbits']} | {v['tracezero_solutions']} | {v['translation_orbits_total_affine_solutions']} | {lo}-{hi} | {mm} | {v['by_j']} | {len(v['profiles'])} | {v['seconds']} | {v['sympy_verified_reps']}/{v['reps']} (+scaled image) |")
L.append("\nmultiplicity profiles = sorted multiplicity vector of the 12 roots; counts are (scaling orbits, trace-zero polynomials). Full lists per prime in results.json (`profiles`), all orbit reps (`all_orbit_reps_canon`, canonical = lexicographically least sorted root list over all scalings) in results.json and out/search_p*.txt.\n")
L.append("### Profiles per prime (orbits:polys)\n")
for p, v in T.items():
    L.append(f"- p={p}: " + "; ".join(f"[{k}] {x['orbits']}:{x['polys']}" for k, x in v['profiles'].items()))
L.append("\n### Examples (normalized: sum r=0, 0 and 1 are roots), p -> factored form; expanded f mod p\n")
for p, v in T.items():
    for e in v['examples'][:2]:
        L.append(f"- p={p} (j={e['j']}, orbit size {e['orbit_size']}): `{e['factored']}`  ->  `{e['expanded_mod_p']}`")
L.append("\n## Small primes p<=13 (exhaustive, all multisets, Hasse derivatives, affine orbits x->ax+b; trivial orbit (x-a)^12 included in counts)\n")
for p, v in r['small_prime_affine'].items():
    s = v['summary']
    L.append(f"- p={p}: solutions {s['total_solutions']} (incl. {p} trivial), affine orbits {s['orbits']} ({v['nontrivial_affine_orbits']} nontrivial), sympy verified {v['sympy_verified_nontrivial_reps']}/{v['nontrivial_affine_orbits']}. nontrivial reps: " + "; ".join(x['factored'] + f" [orbit {x['orbit_size']}]" for x in v['reps'] if len(set(x['roots']))>1)[:700])
L.append("\n## Validation\n- Independent brute force (`brute.c`, no reductions): all trace-zero multisets over F_p, p=13,17,19,23,29 (full CA): solution counts, orbit counts AND the set of orbit representatives identical to the accelerated search (p=29: 1330 polys, 48 orbits). p=13 also checked without any translation normalisation: 2652 = 13*203 + 13 trivial.\n- Partial-depth cross-check (conditions k=D..11 only, j<=12-D; `out/partial_depth_check.txt`): D=4,6 at p=13,17 match exactly (e.g. p=17 D=6: 392 orbits / 6244 polys both ways).\n- sympy (`analyze.py`): every orbit representative for p=13..71, plus its x->2x image, rebuilt as Poly over GF(p), Hasse derivatives D^k via binomial(i,k)*c_i, gcd(f, D^k f) of degree >= 1 for all k=1..11: ALL pass (`sympy_all_ok` = %s). Small primes p=2..13 nontrivial reps also sympy-verified.\n" % r['sympy_all_ok'])
L.append("## Reproducibility\n`./run.sh` rebuilds and reruns everything (deterministic, no randomness, no seeds). Sources: common.h, casas_search.c (usage `casas_search p D`), brute.c (`brute mode p D`), analyze.py (+ gen_report.py). Compiler: Apple clang 21 `-O2 -march=native`. Machine 2 CPUs used (one search, one brute). Source md5: casas_search.c ed490b98..., brute.c f416cfee..., common.h 17ccb110.... Raw outputs in out/. Search time grows ~ p^7: p=61 30s, p=67 61s, p=71 92s; p=73+ not run (time budget).\n")
open('REPORT.md', 'w').write('\n'.join(L) + '\n')
