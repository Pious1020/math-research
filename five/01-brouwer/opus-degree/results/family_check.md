# Family F(n,k) check

## reproduces search optimum (gap = -f_k)

n=11 k=2: family gap 0.6636680391  search gap 0.6636680391
n=11 k=3: family gap 0.6783632723  search gap 0.6783632723
n=11 k=4: family gap 0.6973510775  search gap 0.6973510775
n=11 k=5: family gap 0.7237924626  search gap 0.7237924626
n=12 k=2: family gap 0.6558819227  search gap 0.6558819227
n=12 k=3: family gap 0.6672580304  search gap 0.6672580304
n=12 k=4: family gap 0.6814145570  search gap 0.6814145570
n=12 k=5: family gap 0.7001376971  search gap 0.7001376971
n=12 k=6: family gap 0.7001376971  search gap 0.7001376971
n=13 k=2: family gap 0.6495200865  search gap 0.6495200865
n=13 k=3: family gap 0.6585837534  search gap 0.6585837534
n=13 k=4: family gap 0.6695408084  search gap 0.6695408084
n=13 k=5: family gap 0.6834925045  search gap 0.6834925045
n=13 k=6: family gap 0.7020931923  search gap 0.7020931923
n=14 k=2: family gap 0.6442225835  search gap 0.6442225835
n=14 k=3: family gap 0.6516115101  search gap 0.6516115101
n=14 k=4: family gap 0.6603407670  search gap 0.6603407670
n=14 k=5: family gap 0.6711355540  search gap 0.6711355540
n=14 k=6: family gap 0.6849909308  search gap 0.6849909308
n=14 k=7: family gap 0.6849909308  search gap 0.6849909308
n=15 k=2: family gap 0.6397418282  search gap 0.6397418282
n=15 k=3: family gap 0.6458794430  search gap 0.6458794430
n=15 k=4: family gap 0.6529957247  search gap 0.6529957247
n=15 k=5: family gap 0.6615936443  search gap 0.6615936443
n=15 k=6: family gap 0.6723112225  search gap 0.6723112225
n=15 k=7: family gap 0.6861143066  search gap 0.6861143066
n=16 k=2: family gap 0.6359017738  search gap 0.6359017738
n=16 k=3: family gap 0.6410801513  search gap 0.6410801513
n=16 k=4: family gap 0.6469914358  search gap 0.6469914358
n=16 k=5: family gap 0.6539994097  search gap 0.6539994097
n=16 k=6: family gap 0.6625342575  search gap 0.6625342575
n=16 k=7: family gap 0.6732096612  search gap 0.6732096612
n=16 k=8: family gap 0.6732096612  search gap 0.6732096612

max |family - search| = 4.96e-11

## gap_k(F(n,k)) for larger n

| n | k=2 | k=3 | k=4 | k=5 | k=6 | k=8 |
|---|---|---|---|---|---|---|
| 16 | 0.635902 | 0.641080 | 0.646991 | 0.653999 | 0.662534 | 0.686981 |
| 20 | 0.624806 | 0.627749 | 0.630969 | 0.634598 | 0.638764 | 0.649352 |
| 30 | 0.610917 | 0.612043 | 0.613216 | 0.614467 | 0.615817 | 0.618889 |
| 50 | 0.600472 | 0.600834 | 0.601198 | 0.601572 | 0.601961 | 0.602790 |
| 100 | 0.592990 | 0.593074 | 0.593155 | 0.593238 | 0.593321 | 0.593492 |
| 200 | 0.589355 | 0.589375 | 0.589394 | 0.589414 | 0.589433 | 0.589472 |
| 400 | 0.587562 | 0.587567 | 0.587572 | 0.587577 | 0.587581 | 0.587591 |

## k proportional to n (k = n/2 - 1)

n=16 k=7: gap 0.673210
n=20 k=9: gap 0.656250
n=30 k=14: gap 0.633038
n=50 k=24: gap 0.614177
n=100 k=49: gap 0.599968
n=200 k=99: gap 0.592869
