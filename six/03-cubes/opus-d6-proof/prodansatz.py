# Product ansatz mu = mu_A (on Z_{2^a}, fixed) x mu_B (on Z_{3^b}, layer-invariant, LP).  Check max mass ratio.
import numpy as np, itertools, sys
from scipy.optimize import linprog
def layer3(v, b):
    if v == 0: return b
    k = 0
    while v % 3 == 0: v //= 3; k += 1
    return k
def run(a, b, muA):
    A2 = 2**a; B3 = 3**b; P = A2*B3
    # variables q_k, k=0..b (per element of 3-layer k). constraints for each y=(yA, yB-layer rep)
    reps = [0] + [3**k for k in range(b)]  # representative of each layer (layer b = 0)
    size = {layer3(r, b): (1 if r == 0 else 2*3**(b-1-layer3(r, b))) for r in reps}
    rows = []
    for yA in range(A2):
        for r in reps:
            row = np.zeros(b+1)
            for j in range(1, 6):
                # preimages x=(xA,xB): j xA = yA, j xB = r
                for xA in range(A2):
                    if (j*xA) % A2 != yA or muA[xA] == 0: continue
                    for xB in range(B3):
                        if (j*xB) % B3 == r: row[layer3(xB, b)] += muA[xA]
            rows.append(row)
    c = 6 / P
    obj = -np.array([size[k] for k in range(b+1)], float)   # maximise mass of mu_B (mu_A normalised)
    res = linprog(obj, A_ub=np.array(rows), b_ub=np.full(len(rows), c), bounds=[(0, None)]*(b+1), method='highs')
    return -res.fun, res.x / c
if __name__ == '__main__':
    a, b = int(sys.argv[1]), int(sys.argv[2])
    best = None
    A2 = 2**a
    grid = np.linspace(0, 1, 21)
    for w in itertools.product(grid, repeat=a+1):  # weight per 2-layer (layer i: v2 = i, layer a = 0)
        def l2(x):
            if x == 0: return a
            i = 0
            while x % 2 == 0: x //= 2; i += 1
            return i
        sizes = [2**(a-1-i) if i < a else 1 for i in range(a+1)]
        tot = sum(w[i]*sizes[i] for i in range(a+1))
        if tot == 0: continue
        muA = [w[l2(x)]/tot for x in range(A2)]
        mass, q = run(a, b, muA)
        if best is None or mass > best[0]: best = (mass, w, q)
    print('a',a,'b',b,'best mass',round(best[0],5),'(need>=1) muA layer weights',best[1],'q/c',np.round(best[2],4))
