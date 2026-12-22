"""The first snapshot of ../certified.json that I read (62363 bytes, before it was regenerated at
17:00:43) had these six 'strict' graphs.  Their hex codes were copied from that read.  Same test as
decompose_certified.py: each must be a P4-gadget graph G(H), H threshold, k=c(H)+2, deficit f(n-2)."""
import numpy as np
from gadget import f, deficit_all
from classify_extremal import adjacency, decompose

OLD = [  # n, k, graph code
    (11, 7, '0x73ddefbc053bbc'),
    (12, 6, '0x3f4861e7c7c78070e'),
    (13, 8, '0x30aad55bffbf5bd7f004'),
    (14, 3, '0x125f04900123ff042080484'),
    (15, 6, '0x1a5de39d3f39002005ffc606002'),
    (16, 10, '0xe0b9cf260e7732c839ff9dbefff337'),
]
for n, k, code in OLD:
    A = adjacency(n, int(code, 16))
    res = decompose(A)
    assert res is not None, (n, code)
    H, seq = res
    assert seq is not None and k == seq.count('J') + 2, (n, k, seq)
    d = deficit_all(A)[k]
    assert abs(d - f(n - 2)) < 1e-9, (n, d, f(n - 2))
    print(f"old snapshot n={n} k={k}: G(H), H threshold with creation word {seq} (c={seq.count('J')}), "
          f"deficit {d:.12f} = f(n-2) = {f(n - 2):.12f}")
print("OLD SNAPSHOT: all six are P4-gadget graphs over threshold cores, deficit f(n-2)")
np.seterr(all='ignore')
