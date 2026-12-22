# 02-union / sonnet-search — Conjecture 2, Phase 1

Exact (integer bitmask + numpy) stress search for closed-neighbourhood union families
F(G) = {N[S]: S ⊆ V}, including the empty union, n = 11..20. Does any vertex of a nonclique component lie in
less than half, or exactly half, of the distinct sets of F? **Result: never less; exactly half happens, and exactly at simplicial vertices.** See hypotheses.md.

## Files
- `union_search.py`: engine, 13 graph generators, hill-climber, self-tests, exhaustive n ≤ 6. `python3 union_search.py --seed 1 --budget 340 --out data` (~330 s, one process).
  Exact replay independent of machine speed: `--max-graphs N --hill-runs M` (each graph is seeded by `"seed|gen|n|idx"`).
- `analyze.py`: re-checks H1/H2 from logged graphs, plus adversarial hill-climb on non-simplicial vertices (~65 s).
- `mechanism.py`: tests the A ↦ A ∪ N[v] pairing idea (refuted).
- `hypotheses.md`: findings and hypotheses.
- `data/summary-seed1.json`: counts per generator/n, feature signatures, min ratios, closest approach above 1/2, hill results.
  `data/graphs.jsonl.gz` (38 MB): all 1,035,834 evaluated graphs as closed-neighbourhood masks with |F| and min cnt.
  `data/hits_lt_half.jsonl` (empty: no counterexample), `data/hits_eq_half_sample.jsonl` (3 per generator/n),
  `data/analysis-seed1.json`, `data/mechanism-H5.json`, `data/run-seed1.log`.

## Random-phase graphs per n
11: 289523, 12: 289511, 13: 144755, 14: 96512, 15: 72384, 16: 48256, 17: 36192, 18: 26325, 19: 18096, 20: 12597.

## Caveats
- Conjecture 2's exact statement was not on disk; the reading above (distinct sets, ∅ included, nonclique components only) is my interpretation.
- Evidence is empirical; sampling is dense in sparse/twin/join families but not exhaustive for n ≥ 7.
