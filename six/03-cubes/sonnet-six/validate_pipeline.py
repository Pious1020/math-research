"""Validate the CEGAR pipeline on d=5,7,8 where counterexamples are known (REPORT.md / proof.md)."""
import cegar
# known B sets
checks = [(16,5,[0,4,12]),(24,7,[0,6,18]),(36,8,[0,6,24,30]),(80,5,[0,4,12,16,20,28,32,36,44,48,52,60,64,68,76]),(32,9,[0,8,24])]
for m,d,B in checks:
    c,st = cegar.find_cubes(m,d,B,maxout=4)
    c1,st1 = cegar.find_cubes(m,d-1,B,maxout=4)
    print(f"m={m} d={d} |B|={len(B)}: d-cubes avoiding B: {len(c)} (status {st}); (d-1)-cubes avoiding B: {len(c1)}")
    assert len(c)==0 and len(c1)>0
# full pipeline: counterexamples must be found
for m,d in [(16,5),(24,7),(36,8),(32,9)]:
    r = cegar.run(m,d,None,verbose=False)
    print("pipeline d=%d m=%d ->"%(d,m), r)
    assert r is not None and r[1] is not None
# and none for d=5 at m=10,15,20(?) etc: m multiples of 5 below 80 conj holds exhaustively (REPORT)
for m in [10,15,20,25,30,35,40,45,50,60,70,75]:
    r = cegar.run(m,5,None,verbose=False)
    assert r is not None and r[1] is None, (m,r)
print("d=5 none for m in 10..75 (multiples of 5): OK; consistent with REPORT")
