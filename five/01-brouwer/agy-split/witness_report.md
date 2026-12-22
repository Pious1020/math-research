# Phase 1 Computational Search: Brouwer's Inequality on Near-Threshold Split Graphs ($n = 11..16$)

Target inequality: $S_k(G) = \sum_{i=1}^k \mu_i(L(G)) \le m + \frac{k(k+1)}{2}$, with $\mathrm{gap}_k(G) = S_k(G) - m - \frac{k(k+1)}{2}$.

## Summary Across $n = 11..16$

| $n$ | Non-Thresh Evals | Time (s) | Ties/Violations | Best $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | Best $\mathrm{gap}_k$ (float64) | Source |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---|
| 11 | 486,969 | 9.4 | 0 | 4 | (5, 6) | 24 | 1 | 1 | `-0.002745577657` | `stage2_exhaustive_1flip` |
| 12 | 651,371 | 11.5 | 0 | 4 | (5, 7) | 26 | 1 | 1 | `-0.002001000841` | `stage2_exhaustive_1flip` |
| 13 | 891,072 | 14.0 | 0 | 4 | (5, 8) | 36 | 1 | 1 | `-0.001503143055` | `stage2_exhaustive_1flip` |
| 14 | 1,287,929 | 17.7 | 0 | 4 | (5, 9) | 32 | 1 | 1 | `-0.001157686602` | `stage2_exhaustive_1flip` |
| 15 | 2,029,762 | 24.7 | 0 | 4 | (5, 10) | 43 | 1 | 1 | `-0.000910491684` | `stage2_exhaustive_1flip` |
| 16 | 3,544,976 | 39.5 | 0 | 3 | (4, 12) | 33 | 1 | 1 | `-0.000728957859` | `stage2_exhaustive_1flip` |

## Best Witness Details & Exact Characteristic Polynomials

### $n = 11$ (Best at $k = 4$)

- **Gap (50 digits)**: `-0.0027455776574953147956687054104486409386590618615162`
- **Split structure**: $c = 5$, $s = 6$, $m = 24$, degrees = `[9, 9, 7, 5, 4, 4, 3, 3, 2, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=11$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[10, 0, 1, 9]` (verified: `True`)
- **Graph hex**: `0x18fbfeff`
- **Exact integer eigenvalues**: `[(8, 1), (6, 1), (4, 1), (3, 2), (2, 1), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x - 8)^1` (degree 1)
  - `(x - 6)^1` (degree 1)
  - `(x - 4)^1` (degree 1)
  - `(x - 2)^1` (degree 1)
  - `(x)^1` (degree 1)
  - `(x - 3)^2` (degree 1)
  - `(x**2 - 11*x + 9)^1` (degree 2)
  - `(x**2 - 11*x + 11)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 0
  1 1 1 1 0 1
  1 1 1 0 0 0
  1 0 0 0 0 0
  0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 9) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 8) | 17 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 3 | (4, 7) | 22 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 4 | (5, 6) | 24 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 5 | (6, 5) | 30 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 6 | (7, 4) | 33 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 7 | (8, 3) | 33 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 8 | (9, 2) | 38 | 1 | 1 | `-0.0027455777` | `stage2_exhaustive_1flip` |
| 9 | (9, 2) | 52 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

### $n = 12$ (Best at $k = 4$)

- **Gap (50 digits)**: `-0.0020010008408589735772077415654352265043340925870633`
- **Split structure**: $c = 5$, $s = 7$, $m = 26$, degrees = `[10, 10, 8, 4, 4, 3, 3, 3, 3, 2, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=12$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[11, 0, 1, 9]` (verified: `True`)
- **Graph hex**: `0x47effeff`
- **Exact integer eigenvalues**: `[(9, 1), (5, 1), (3, 4), (2, 1), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x - 9)^1` (degree 1)
  - `(x - 5)^1` (degree 1)
  - `(x - 2)^1` (degree 1)
  - `(x)^1` (degree 1)
  - `(x - 3)^4` (degree 1)
  - `(x**2 - 12*x + 10)^1` (degree 2)
  - `(x**2 - 12*x + 12)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 1 0
  1 1 1 1 1 0 1
  1 1 1 1 0 0 0
  0 0 0 0 0 0 0
  0 0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 10) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 9) | 19 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 3 | (4, 8) | 25 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 4 | (5, 7) | 26 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 5 | (6, 6) | 31 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 6 | (7, 5) | 34 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 7 | (8, 4) | 36 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 8 | (9, 3) | 43 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 9 | (10, 2) | 47 | 1 | 1 | `-0.0020010008` | `stage2_exhaustive_1flip` |
| 10 | (10, 2) | 63 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

### $n = 13$ (Best at $k = 4$)

- **Gap (50 digits)**: `-0.0015031430545418192982339269660654920215092402033164`
- **Split structure**: $c = 5$, $s = 8$, $m = 36$, degrees = `[11, 11, 10, 10, 4, 4, 4, 4, 4, 4, 4, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=13$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[11, 0, 2, 12]` (verified: `True`)
- **Graph hex**: `0xff7f9ff7ff`
- **Exact integer eigenvalues**: `[(11, 2), (4, 6), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x)^1` (degree 1)
  - `(x - 11)^2` (degree 1)
  - `(x - 4)^6` (degree 1)
  - `(x**2 - 13*x + 11)^1` (degree 2)
  - `(x**2 - 13*x + 13)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 1 1 0
  1 1 1 1 1 1 0 1
  1 1 1 1 1 1 0 0
  1 1 1 1 1 1 0 0
  0 0 0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 11) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 10) | 21 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 3 | (4, 9) | 29 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 4 | (5, 8) | 36 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 5 | (6, 7) | 34 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 6 | (7, 6) | 38 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 7 | (8, 5) | 51 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 8 | (9, 4) | 42 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 9 | (10, 3) | 51 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 10 | (11, 2) | 57 | 1 | 1 | `-0.0015031431` | `stage2_exhaustive_1flip` |
| 11 | (11, 2) | 75 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

### $n = 14$ (Best at $k = 4$)

- **Gap (50 digits)**: `-0.0011576866021642684329874632363158894995286744192485`
- **Split structure**: $c = 5$, $s = 9$, $m = 32$, degrees = `[12, 12, 9, 5, 4, 4, 3, 3, 3, 3, 2, 2, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=14$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[13, 0, 1, 10]` (verified: `True`)
- **Graph hex**: `0x30fefffdff`
- **Exact integer eigenvalues**: `[(10, 1), (6, 1), (4, 1), (3, 4), (2, 2), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x - 10)^1` (degree 1)
  - `(x - 6)^1` (degree 1)
  - `(x - 4)^1` (degree 1)
  - `(x)^1` (degree 1)
  - `(x - 2)^2` (degree 1)
  - `(x - 3)^4` (degree 1)
  - `(x**2 - 14*x + 12)^1` (degree 2)
  - `(x**2 - 14*x + 14)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 1 1 1 0
  1 1 1 1 1 1 1 0 1
  1 1 1 1 1 0 0 0 0
  1 0 0 0 0 0 0 0 0
  0 0 0 0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 12) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 11) | 23 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 3 | (4, 10) | 26 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 4 | (5, 9) | 32 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 5 | (6, 8) | 36 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 6 | (7, 7) | 35 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 7 | (8, 6) | 43 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 8 | (9, 5) | 59 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 9 | (10, 4) | 59 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 10 | (11, 3) | 67 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 11 | (12, 2) | 68 | 1 | 1 | `-0.0011576866` | `stage2_exhaustive_1flip` |
| 12 | (12, 2) | 88 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

### $n = 15$ (Best at $k = 4$)

- **Gap (50 digits)**: `-0.00091049168448276996030716461548320021676925785517521`
- **Split structure**: $c = 5$, $s = 10$, $m = 43$, degrees = `[13, 13, 12, 11, 4, 4, 4, 4, 4, 4, 4, 4, 3, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=15$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[13, 0, 1, 14]` (verified: `True`)
- **Graph hex**: `0x7f9ffdffdfff`
- **Exact integer eigenvalues**: `[(13, 1), (12, 1), (4, 7), (3, 1), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x - 13)^1` (degree 1)
  - `(x - 12)^1` (degree 1)
  - `(x - 3)^1` (degree 1)
  - `(x)^1` (degree 1)
  - `(x - 4)^7` (degree 1)
  - `(x**2 - 15*x + 13)^1` (degree 2)
  - `(x**2 - 15*x + 15)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 1 1 1 1 0
  1 1 1 1 1 1 1 1 0 1
  1 1 1 1 1 1 1 1 0 0
  1 1 1 1 1 1 1 0 0 0
  0 0 0 0 0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 13) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 12) | 25 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 3 | (4, 11) | 35 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 4 | (5, 10) | 43 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 5 | (6, 9) | 43 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 6 | (7, 8) | 56 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 7 | (8, 7) | 65 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 8 | (9, 6) | 56 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 9 | (10, 5) | 72 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 10 | (11, 4) | 75 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 11 | (12, 3) | 78 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 12 | (13, 2) | 80 | 1 | 1 | `-0.0009104917` | `stage2_exhaustive_1flip` |
| 13 | (13, 2) | 102 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

### $n = 16$ (Best at $k = 3$)

- **Gap (50 digits)**: `-0.00072895785901558188177101292802013938041960787373712`
- **Split structure**: $c = 4$, $s = 12$, $m = 33$, degrees = `[14, 14, 8, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 1, 1]`
- **Exact non-threshold verification**: `is_split=True`, `is_threshold_peeling=False` (residual $|V|=16$), `2x2 crossings=1`, `hamming_to_ferrers=1`, induced $P_4$ = `[15, 0, 1, 10]` (verified: `True`)
- **Graph hex**: `0x7effffdff`
- **Exact integer eigenvalues**: `[(9, 1), (3, 5), (2, 5), (0, 1)]`
- **Characteristic polynomial factors** ($\det(xI - L)$):
  - `(x - 9)^1` (degree 1)
  - `(x)^1` (degree 1)
  - `(x - 3)^5` (degree 1)
  - `(x - 2)^5` (degree 1)
  - `(x**2 - 16*x + 14)^1` (degree 2)
  - `(x**2 - 16*x + 16)^1` (degree 2)
- **Sorted incidence matrix $B$** ($c \times s$):
```
  1 1 1 1 1 1 1 1 1 1 1 0
  1 1 1 1 1 1 1 1 1 1 0 1
  1 1 1 1 1 0 0 0 0 0 0 0
  0 0 0 0 0 0 0 0 0 0 0 0
```

#### Best Non-Threshold Gap by $k$ ($1 \le k \le n-2$)

| $k$ | $(c, s)$ | $m$ | Crossings | Hamming Dist | $\mathrm{gap}_k$ | Source |
|---:|:---:|---:|---:|---:|---:|:---|
| 1 | (2, 14) | 3 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |
| 2 | (3, 13) | 27 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 3 | (4, 12) | 33 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 4 | (5, 11) | 40 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 5 | (6, 10) | 45 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 6 | (7, 9) | 60 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 7 | (8, 8) | 68 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 8 | (9, 7) | 70 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 9 | (10, 6) | 82 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 10 | (11, 5) | 85 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 11 | (12, 4) | 90 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 12 | (13, 3) | 88 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 13 | (14, 2) | 93 | 1 | 1 | `-0.0007289579` | `stage2_exhaustive_1flip` |
| 14 | (14, 2) | 117 | 1 | 1 | `-0.5857864376` | `stage2_exhaustive_1flip` |

