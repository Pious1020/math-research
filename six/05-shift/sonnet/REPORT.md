# Conjecture 5.4 of arXiv:2609.04980 — attack report (sonnet, 2026-12-20)

Scope: `σ(n+h) = k·σ(n)` has infinitely many solutions n for every h,k ≥ 1 (Fatehizadeh–Luca, arXiv:2609.04980v1, §5.3, Conjecture 5.4).
Resources used: one process / one core, < 100 MB RAM, no subagents, no remote compute (network only to fetch arXiv, OEIS text, one Wikipedia page).
Everything below is labelled **[proved]**, **[exact computation]**, **[conditional on Dickson/H]**, **[recalled, not re-verified]** or **[not achieved]**.

## 0. Bottom line

1. **No unconditional infinite family for any (h,k) with k ≥ 2 [not achieved].** Only unconditional infinitude I can source is Ford (IMRN 2022, k = 1, a positive proportion of h) — quoted from 2609.04980 §1 (ref [7]); I did not re-read Ford. So Conj. 5.4 is already a theorem for k=1 and a positive-proportion set of h (the paper mentions Ford in §1 but not in the remarks after Conj. 5.4).
2. **Necessary condition for any "fixed part × polynomial primes" construction [proved, Lemma L]:** `σ(B)·A = k·σ(A)·B`, with A|n, B|n+h the fixed parts. Consequences: (1,1) needs an **odd multiperfect number**; (1,k) needs an **m-perfect B with m ≥ k, coprime to A, I(A)=m/k**; so the method cannot reach (1,k) for any k unless such B exists (k ≥ 12: no m-perfect number of index ≥ 12 known to me [recalled]).
3. **Universal four-prime identity [proved, Prop. I]** generalizing Thm 5.1 to any (A,B,a1,a2,b1,b2) with `A a1 a2 = B b1 b2` and `σ(B)A = kσ(A)B`; h enters only through a linear Diophantine line. Thm 5.1 is the instance (A,B;a1,a2;b1,b2;h)=(1,6;6,28;7,4;1). All forms are linear ⇒ **Dickson's conjecture suffices** (weaker than "Hypothesis H" used in the paper). Cleanest special case (§3.5): for **any k-perfect B and any h**, `n=(Bcu−1)(w−1)`, `n+h=B(u−1)(cw−1)`, `B(c−1)u−(Bc−1)w=h+1−B` is an exact identity with σ(n+h)=kσ(n) whenever the four forms are prime; for A=1 it needs gcd(h,B)=1 (necessary) and an admissible c (found for **all 2661 tested pairs (B,h)**: 30 multiperfect B with k=2..6, every h ≤ 300 coprime to B; max minimal c = 15). Hence **[conditional on Dickson + admissibility, verified for h ≤ 300]: (h,k) holds whenever some k-perfect B has gcd(h,B)=1**, e.g. k=2: every odd h ≤ 300.
4. **Conditional coverage [exact computation + Prop. I]:** for h ≤ 64, k ≤ 6, a four-prime Dickson family with proven identity + admissibility exists in **186 of 384 cells** (k=1: 33, k=2: 61, k=3: 39, k=4: 25, k=5: 16, k=6: 12). Each has ≥ 6 explicit solutions found and verified in exact integer arithmetic (1146 distinct; 0 failures; primes > 2⁶⁴ are BPSW/MR-probable, not certified). Plus a lifting lemma extends each cell to infinitely many h (§3.4).
5. **Exhaustive sieve [exact computation]:** all (n ≤ 3 999 999 000, h ≤ 64, any integer k): 714 240 solutions. For **k ≥ 5 the only solutions have n ≤ 71** (sporadic, e.g. n=1 trivial). Nontrivial solutions (n > 1000) exist only for k ≤ 4. So the conjecture for k ≥ 5 has *no* numerical support below 4·10⁹; the first nontrivial explicit solutions I can exhibit for k=5,6 are family members of size 10³⁷–10⁷¹ (primality of primes > 2⁶⁴ is BPSW + 40-round MR, **not a proof**).

## 1. Definitions and sources (actual text)

2609.04980 (Fatehizadeh & Luca, 4 Sep 2026): σ, I(n)=σ(n)/n, B_h={n: σ(n)|σ(n+h)}, V_h={v≥2: I(v)/I(v+h)∈ℕ}, A_{h,λ}(x)=#{n≤x: n+h≥1, σ(n+h)=λσ(n)}.
**Conjecture 5.4:** for every pair of positive integers h,k: `#{n ≥ 1 : σ(n+h) = kσ(n)} = ∞` ((1,1) = Erdős–Sierpiński).
Thm 5.1: n_t=(252t+223)(6t+5), N_t=n_t+1=6(7t+6)(36t+31); if the four forms are prime then σ(N_t)=2σ(n_t); H ⇒ infinite; BH ⇒ F(x) ~ (8S/(3√42))√x/(log x)⁴. Conj 5.5: V_1=∅. Cor 3.9: sup_k A_{h,k}(x) ≪_h x/(log x)².
Cited paper [6] = arXiv:2605.21524 (Fatehizadeh, 19 May 2026): proves A_k(x) ≪ x/√(log log log x) (h=1), same four-prime family as Thm 4.1 (k=2, H-conditional), Conj 4.2 (h=1, all k), data: k=2 `{5,125,1253,1673,3127,5191,7615,12035}`, k=3 `{1,1919,2759,11219}`. [27] (Torabi–Fatehizadeh, Persian) not accessible.
Checked: [6]'s lists are correct and *complete* below 43817 (k=2) and 27089 (k=3) (next solutions 43817, 27089 — sieve).

## 2. Exhaustive sieve (exact)

`scripts/sigsieve.c`: segmented σ-sieve, n < 2³², σ < 2⁵³ so all arithmetic is exact in double/uint64; test σ(n+h)/σ(n) ∈ ℤ via correctly-rounded double division (no false ±: distance of a non-integer quotient to ℤ ≥ 1/σ(n) ≫ rounding error) and integer re-check `S2 == k·S1`. 198 s on one core. Output `out/hits_4e9_h64.txt` (h k n).
Validation: (V1) independent numpy divisor-sum sieve, n ≤ 3·10⁶, h ≤ 64: hit sets identical (18581); (V2) sympy `divisor_sigma` (factorint) re-check of all 588 hits with k ≥ 4 + 3000 random others: 0 failures; (V3) all 266 family solutions with n ≤ 4·10⁹ present in sieve output; (V4) re-run on offset window [1 234 567 891, 1 237 000 000] (different segment alignment) gives identical 422 hits. Known data reproduced: 9 solutions of σ(n+1)=σ(n) below 10⁴, **113 below 10⁷** (Hunsucker–Nebb–Stearns), 818 below 4·10⁹.
Counts (all h ≤ 64): k=1: 657 247; k=2: 49 738; k=3: 6 667; k=4: 297 (223 with n>1000); k≥5: only n ≤ 71 (e.g. (h,k,n)=(49,5,71)); max n for k ≥ 5 is 71.
(1,1): 818; (1,2): 990 (Thm 5.1 first member n_13=290417, N=2·3·97·499; next t∈T: 2173, 2963, 3773, …); (1,3): 277; **(1,4): 12 solutions**, first 37033919 (=13·863·3301; n+1=2⁶3²5·7·11·167): 37033919, 141162839, 264995639, 596672999, 606523679, 630777839, 791656319, 920424119, 1060332839, 1379454719, 1954690919, 3799661039; (1,5),(1,6): **none**.
k=4 solutions with n>1000 occur only for h ∈ {1,7,11,13,17,19,23,25,29,31,37,41,43,47,49,53,59,61} — all coprime to 6.
Theorem 5.1 numerics (`scripts/check_thm51.py`): polynomial identities exact; σ(N_t)=2σ(n_t) verified independently for first 200 members; #T(t≤3·10⁶)=579; S≈15.375 (primes<2·10⁶); BH with the exact integrand ∏1/log f_i(t): predicted 572.1, actual 579 (ratio 1.01; also 0.97, 1.04 at 10⁵, 10⁶). The paper's displayed leading term (log u)⁻⁴ is asymptotically right but converges very slowly (2.4× off at 3·10⁶).

## 3. Theory

### 3.1 Lemma L (necessary condition) [proved]
Let A,B ≥ 1, P_i,Q_j ∈ ℤ[x] nonconstant with positive leading coefficient, e_i,f_j ≥ 1. Suppose for infinitely many t: n_t = A∏P_i(t)^{e_i}, n_t+h = B∏Q_j(t)^{f_j} (P_i(t),Q_j(t) distinct primes ∤AB) and σ(n_t+h)=kσ(n_t). Then `σ(B)A = kσ(A)B`, and gcd(A,B) | h.
*Proof.* σ(p^e)/p^e = 1+O(1/p); the polynomial primes → ∞, so I(n_t)→I(A), I(n_t+h)→I(B), (n_t+h)/n_t→1. Then k = I(n_t+h)/I(n_t)·(n_t+h)/n_t → I(B)/I(A). gcd: A|n_t, B|n_t+h. ∎ (Same proof works for any infinite sequence of solutions whose cofactors have ω = o(P⁻).)

### 3.2 Corollaries [proved]
* h=1 ⇒ gcd(A,B)=1 ⇒ B|σ(B), σ(B)=mB, and I(A)=m/k ≥ 1 ⇒ **m ≥ k**, equality iff A=1.
* (1,1): k=1 ⇒ I(A)=I(B)=m integer, A,B m-perfect, coprime. Polynomial primes are odd, one of n,n+1 is even, so its fixed part is even (I ≥ 3/2 ⇒ m ≥ 2), the other fixed part is odd and >1 ⇒ **an odd m-perfect number (m ≥ 2; m=2: odd perfect) must exist.** Open (Wikipedia, Multiply perfect number: "unknown whether there are any odd multiply perfect numbers other than 1"). This is the same obstruction as Conj. 5.5/Prop 3.1 (v∈V_1 ⇒ v multiperfect), seen from the construction side.
* (1,k), k ≥ 2: needs m-perfect B (m ≥ k) with A of abundancy m/k, coprime. k ≤ 6 realised with A=1 and B=6, 120, 30240, 31998395520, 154345556085770649600 (OEIS A007539/A046060/A046061; σ(B)=kB re-checked exactly). k ≥ 12: m-perfect numbers of index ≥ 12 not known to me [recalled: indices ≤ 11 known].
* Size: I(B)=kI(A) ≥ k ⇒ B ≥ least integer of abundancy ≥ k (k=5: ≈1.2·10⁸, k=6: ≈1.3·10¹⁴ [OEIS A023199, recalled]). Even h and k ≥ 4: A,B same parity; both even ⇒ I(B) ≥ 3k/2 (k=4: I(B) ≥ 6 ⇒ B ≳ 1.3·10¹⁴ [recalled, A023199]; the explicit instances found use a 6-perfect B ≈ 1.5·10²⁰), both odd ⇒ odd B with I ≥ k. This explains why the k=4 sieve (n ≤ 4·10⁹) only sees h coprime to 6, and why even-h cells for k ≥ 4 need B ≳ 10¹⁴ (found instances: B ≈ 1.5·10²⁰).
* k=1, odd h: needs a pair (A,B) of opposite parity with I(A)=I(B), gcd | h. Found only h=21 (A=42, B=544635) among h ≤ 64 in my search; even h are all covered (Weingartner-type, A=B=g|h).

### 3.3 Proposition I (universal four-prime identity) [proved]
Let A,B,a1,a2,b1,b2,k,h ≥ 1 with (E1) `A a1 a2 = B b1 b2`, (E3) `σ(B)A = kσ(A)B`; β=Aa1−Bb1, γ=Aa2−Bb2, δ=h+A−B; (E2) `βu+γw=δ`. Put P1=a1u−1, P2=a2w−1, Q1=b1u−1, Q2=b2w−1. Then (i) `A·P1P2 + h = B·Q1Q2`; (ii) if P1,P2,Q1,Q2 are distinct primes ∤AB then σ(B Q1Q2)=σ(B)b1b2·uw = kσ(A)a1a2·uw = kσ(A P1P2).
*Proof.* (i) A P1P2 − B Q1Q2 = (Aa1a2−Bb1b2)uw −βu−γw + A−B = −δ + A − B = −h by E1,E2. (ii) σ(P)=P+1 for primes; σ(B)b1b2 = σ(B)A a1a2/B = kσ(A)a1a2 by E1,E3. ∎
If βγ<0 and g=gcd(β,γ)|δ, solutions are (u,w)=(u0+(|γ|/g)s, w0+(|β|/g)s): four linear forms in s. They are admissible iff each is primitive and the product has a free residue mod 2 and mod 3 (p ≥ 5: ≤4 roots < p). Then **Dickson's conjecture ⇒ infinitely many s ⇒ infinitely many n**, pairwise distinct (n increasing in s). Thm 5.1 = (A,B;a1,a2;b1,b2;h)=(1,6;6,28;7,4;1): β=−36, γ=4, δ=−4, line w=9u−1, u=t+1, w=9t+8 ⇒ P1=6t+5, P2=252t+223, Q1=7t+6, Q2=36t+31. One tuple serves every h ≡ B−A (mod g): e.g. same tuple gives (5,2): n=(6u−1)(252u−1), n+5=6(7u−1)(36u−1).
Not all realisations are four-prime; Lemma L constrains all of them.

### 3.4 Lifting lemma [proved]
If (A,B,forms) is an admissible identity for (h,k) and gcd(g,AB)=1, then (gA,gB,same forms) is an admissible identity for (gh,k): n'=gn, n'+gh=g(n+h), σ multiplicative on coprime parts. So under Dickson: **k=2: every h coprime to 6; k=3: coprime to 30; k=4: coprime to 210; k=5: coprime to 2·3·5·7·13·17·19; k=6: coprime to 2·3·5·7·11·13·17·19·31·43·257** (base cells (h=1,k) verified admissible with B=6,120,30240,31998395520,154345556085770649600).

### 3.5 Universal one-parameter (c) family for multiperfect B [proved identity; admissibility computed]
Take A=1, σ(B)=kB, any integer c ≥ 2, (a1,a2,b1,b2)=(Bc,1,1,c). Then E1 holds, E3 holds, and Prop. I reads
`n=(Bcu−1)(w−1)`, `n+h=B(u−1)(cw−1)`, `B(c−1)u − (Bc−1)w = h+1−B` (identity N−n = B(c−1)u−(Bc−1)w+(B−1) checked symbolically, `scripts/universal_b.py`).
σ(n)=Bc·uw, σ(n+h)=σ(B)·u·cw=kBc·uw ⇒ σ(n+h)=kσ(n) when Bcu−1, w−1, u−1, cw−1 are distinct primes ∤B.
Line solvable iff gcd(c−1,B−1) | h+1−B (take gcd(c−1,B−1)=1: always solvable, since gcd(B(c−1),Bc−1)=gcd(c−1,B−1)).
Necessity of gcd(h,B)=1 for A=1 [proved]: n=P1P2 is coprime to B while B | n+h; a prime p | gcd(h,B) would give p | n.
Admissibility (Dickson) is checked per (B,h): result for k=2 (8 perfect numbers up to 2·10¹⁸), k=3 (120,672,523776,459818240), k=4 (30240,32760,2178540,23569920,45532800,142990848), k=5 (8 OEIS), k=6 (6 OEIS): all 2661 pairs (B, h ≤ 300, gcd(h,B)=1) admit c ≤ 15. I did **not** prove admissibility for all (B,h); it is a finite local check at p=2,3 plus primitivity (primitivity of w−1 at p|B holds because w≡h+1 mod p, so w−1≡h≢0).
Explicit check of this family (`scripts/verify_universal.py`): 37 (k,B,h) cases, k=2..6, smallest admissible c ≤ 12, 222 solutions found, all verified exactly (primes, identity, σ(n+h)=kσ(n); independent σ when N<10²⁴): 0 failures. E.g. k=2,B=28,h=3: n=15861835553; k=3,B=120,h=7: n=17174102513; k=4,B=30240,h=11: n=309592368014262691669.
Even h: A=1 impossible (B even); needs A ≠ 1 (cells found in §4 with A=2,6,24,... and huge B).

## 4. Computed families and explicit verified solutions

Pipeline (`scripts/ratios.c`, `tuples.py`, `explicit.py`, `make_tables.py`): (a) enumerate all (A,B,k) with A ≤ 20000, B ≤ 10⁹, σ(B)A=kσ(A)B (85 579 pairs) + OEIS 5/6-perfect numbers; (b) for each pair enumerate (a1,a2,b1,b2) (b ≤ 12 or 24) with E1 and βγ<0, solve E2 per h ≤ 64, test admissibility, keep smallest; (c) scan s with a numpy small-prime sieve, test primes (sympy isprime), and verify each hit: primes, `n+h=B Q1Q2`, σ(n+h)=kσ(n) from the factorisation, and (when n+h < 10²⁴) σ from scratch by factorint (independent). Tables: `out/table_h_k.csv`, `out/coverage_matrix.txt`, solutions `out/explicit_solutions.csv`.
Cells with an identity (h ≤ 64): k=1: all even h and h=21; k=2: all h except {36,48,60}; k=3: 39 cells; k=4: h coprime to 6 except 35, plus {2,34,46,58,62}; k=5: h ∈ {1,5,11,13,17,19,23,29,31,37,41,43,47,53,59,61}; k=6: h ∈ {1,17,23,29,31,37,41,43,47,53,59,61}. "No family" means none found within bounds (A ≤ 2·10⁴, B ≤ 10⁹ or listed multiperfect B, b ≤ 12), **not** a proof of impossibility, except where Lemma L / parity forces huge B (§3.2).
Verified solutions: 1146 distinct (k=1: 198, 2: 366, 3: 234, 4: 150, 5: 96, 6: 102); 0 failures; all four primes < 2⁶⁴ (deterministic primality) for 855 of them (k ≤ 4); independent from-scratch σ for 751; all primes of the k=5,6 (and large k ≤ 4) solutions are BPSW + 40-round MR probable primes (1016 primes tested, none composite) — **not certified**.
Headline instances (h=1; family members, *not* the smallest solutions):
* k=2, B=6: n=427245473 (P=101267·4219, N=6·11251·6329); Thm 5.1 family n_13=290417.
* k=3, B=120: n=261235801559.
* k=4, B=30240: n=107875448346592815839 = 3730714993151·28915489; σ verified from scratch.
* k=5, B=31998395520: n=669671532605075330109311026720494258487679 = 392790764777413344231052799·1704906511701121; N = n+1 = B·2045887814030689·10229439070206731.
* k=6, B=154345556085770649600: n=528334243065087644282915404343863433510563072901797028304930551412326399 (≈5.3·10⁷¹).
Infinitely many members for each is **conditional on Dickson**; counts here are finite verified instances only.

## 5. Obstacles / what would be needed

1. Unconditional: every regular family needs ≥ 2 simultaneously prime linear forms (twin-prime-type, parity barrier). Families whose prime factors lie in a fixed finite set are finite (S-unit equation, Mahler 1933/Siegel). Ford's k=1 route (Maynard–Tao-type tuples, many (A,B) pairs) yields only "some pair of forms", and needs a large supply of coprime-friendly (A,B) with the same h; for k ≥ 2 the supply of pairs with I(B)=kI(A) is extremely thin (k=4: 8 909 pairs with B ≤ 10⁹, none for k=5,6). Not pursued.
2. h=1: regular method ⇔ existence of m-perfect B (m ≥ k) — open for large k; (1,1): odd multiperfect number.
3. k=1, odd h: opposite-parity equal-abundancy pairs with gcd | h.
4. Arbitrary h with k ≥ 4: B astronomically large (parity/abundancy size), families exist but explicit solutions are ≥ 10³⁷.
5. Most sieve solutions (k ≤ 4, n ≤ 4·10⁹) are not members of these four-prime families; e.g. the first (1,4) solution n=37033919=13·863·3301 has n+1=2⁶3²·5·7·11·167, not divisible by 30240. Explaining/proving infinitude for such sporadic types is open.

## 6. Reproduce
`clang -O3 -march=native -o scripts/sigsieve scripts/sigsieve.c -lm && ./scripts/sigsieve 3999999000 64 out/hits_4e9_h64.txt` (≈3.3 min); `./scripts/ratios 20000 1000000000 6 30000000 out/pairs_A2e4_B1e9.txt`; `python3 -I scripts/tuples.py K 64 12 out/fam_kK.json 60000 120`; `python3 -I scripts/explicit.py SMAX TCELL out/x.json out/fam_k*.json`; `python3 -I scripts/validate.py`; `python3 -I scripts/make_tables.py`; `python3 -I scripts/universal_b.py 300 60`; `python3 -I scripts/verify_universal.py`; `python3 -I scripts/check_thm51.py 3000000`.
Downloads (untrusted, read-only): `dl/arxiv-2609.04980`, `dl/arxiv-2605.21524`, `dl/oeis`, `dl/wiki`.

## 7. Caveats
* OEIS/Wikipedia facts marked [recalled] were not re-derived; Ford's theorem is quoted from the paper's introduction.
* Hypothesis-H vs Dickson: all my forms are linear, so Dickson (prime k-tuples) is the exact hypothesis.
* "186 cells" counts cells with a found identity; larger searches may fill more.
