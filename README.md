# Math research

This repository collects proof notes, source code, computational certificates, and verification logs from work on graph theory, combinatorics, number theory, and random polynomials.

- [Research results and open cases](RESULTS.md)
- [Six-vertex hypertournament classification in arity four](six/06-hypertournaments/six-four/proof.md)
- [Six-vertex hypertournament classification in arity three](six/06-hypertournaments/ternary/proof.md)
- [Constant from repeated squaring of permutations](constant/cycles/proof.md)

The results index links to the full arguments and distinguishes proofs from experimental and conditional results. The individual notes identify dependencies and give replay instructions. Some exploratory scripts record paths from the original machine.

The six-vertex arity-four certificates, six-cube bound for sets determined by gcd, and permutation constant can be checked with the Python standard library from the repository root.

```sh
python3 six/06-hypertournaments/six-four/verify.py
python3 six/03-cubes/invariant/verify.py
python3 constant/cycles/integer_check.py
```
