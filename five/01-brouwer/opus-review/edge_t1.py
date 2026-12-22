"""Edge case: at t=1 the two invariant graphs can meet (P4), so complementarity is only for t<1."""
import numpy as np, sys
sys.path.insert(0, '.')
from verify import newton_min
B = np.array([[0., 1.], [1., 0.]])                      # P4: K={0,1}, S={2,3}
for t in (0.9, 0.999, 1.0):
    X, _, _ = newton_min(B, t); Y, _, _ = newton_min(np.ascontiguousarray((1 - B).T), t)
    print('t=%g colsums X=%s  min|eig(I-YX)|=%.3e' % (t, np.round(X.sum(0), 6), np.abs(np.linalg.eigvals(np.eye(2) - Y @ X)).min()))
