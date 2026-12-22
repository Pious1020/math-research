"""Arithmetic in R_N = k[pi]/(pi^N),  k = F_11[xi]/(xi^6 + xi^3 + 1) = F_{11^6}  (xi = primitive 9th root of 1).

An element is a numpy int64 array of shape (N, 6): entry [i, j] = coefficient of pi^i xi^j.
Multiplication uses Kronecker substitution (xi-degree < 11 before reduction, so no overlap).
"""
import numpy as np
from fractions import Fraction as Fr

P = 11


class Ring:
    def __init__(self, N, deg=6, modpoly=(1, 0, 0, 1, 0, 0, 1)):
        # modpoly: coefficients low->high of the monic polynomial defining k over F_11
        self.N, self.D = N, deg
        self.mod = np.array(modpoly, dtype=np.int64)
        assert self.mod[-1] == 1 and len(self.mod) == deg + 1

    def zero(self):
        return np.zeros((self.N, self.D), dtype=np.int64)

    def const(self, c):
        z = self.zero()
        z[0, 0] = c % P
        return z

    def kconst(self, vec):
        z = self.zero()
        z[0, :] = np.array(vec, dtype=np.int64) % P
        return z

    def pi(self, k=1):
        z = self.zero()
        if k < self.N:
            z[k, 0] = 1
        return z

    def reduce_xi(self, C):
        # C: (rows, cols) with cols possibly > D; reduce xi^c for c >= D
        D = self.D
        C = C.copy()
        for c in range(C.shape[1] - 1, D - 1, -1):
            col = C[:, c] % P
            if col.any():
                # xi^c = xi^(c-D) * xi^D,  xi^D = -(mod[0] + ... + mod[D-1] xi^(D-1))
                for t in range(D):
                    if self.mod[t]:
                        C[:, c - D + t] -= col * self.mod[t]
            C[:, c] = 0
        return C[:, :D] % P

    def mul(self, A, B):
        N, D = self.N, self.D
        W = 2 * D - 1
        Wp = W  # stride
        a = np.zeros(N * Wp, dtype=np.int64)
        b = np.zeros(N * Wp, dtype=np.int64)
        for i in range(N):
            a[i * Wp:i * Wp + D] = A[i]
            b[i * Wp:i * Wp + D] = B[i]
        c = np.convolve(a, b)[:N * Wp]
        C = c.reshape(N, Wp)
        return self.reduce_xi(C)

    def add(self, A, B):
        return (A + B) % P

    def sub(self, A, B):
        return (A - B) % P

    def scal(self, c, A):
        return (int(c) % P * A) % P

    def pow(self, A, n):
        R = self.const(1)
        for _ in range(n):
            R = self.mul(R, A)
        return R

    def shift(self, A, k=1):
        Z = self.zero()
        if k < self.N:
            Z[k:] = A[:self.N - k]
        return Z

    def is_zero(self, A):
        return not (A % P).any()

    def val(self, A):
        """pi-adic order (N if zero)."""
        for i in range(self.N):
            if (A[i] % P).any():
                return i
        return self.N

    # --- residue field helpers ---
    def kmul(self, u, v):
        D = self.D
        c = np.convolve(np.array(u, dtype=np.int64), np.array(v, dtype=np.int64))
        C = c.reshape(1, -1)
        return self.reduce_xi(C)[0]

    def kpow(self, u, e):
        r = np.zeros(self.D, dtype=np.int64); r[0] = 1
        b = np.array(u, dtype=np.int64) % P
        while e:
            if e & 1:
                r = self.kmul(r, b)
            b = self.kmul(b, b)
            e >>= 1
        return r

    def kinv(self, u):
        return self.kpow(u, P**self.D - 2)

    def xi_pow(self, j):
        x = np.zeros(self.D, dtype=np.int64)
        x[1 % self.D if self.D > 1 else 0] = 1
        return self.kpow(x, j)

    def inv(self, A):
        a0 = A[0]
        assert (a0 % P).any()
        X = self.kconst(self.kinv(a0))
        two = self.const(2)
        for _ in range(6):
            X = self.mul(X, self.sub(two, self.mul(A, X)))
        return X

    def root(self, A, n):
        """(A)^(1/n) for A == 1 mod pi, n prime to 11, via binomial series."""
        assert A[0, 0] % P == 1 and not (A[0, 1:] % P).any()
        Y = A.copy(); Y[0] = 0
        q = Fr(1, n)
        R = self.const(1)
        Yp = self.const(1)
        coef = Fr(1)
        for j in range(1, self.N):
            coef = coef * (q - (j - 1)) / j
            c = coef.numerator * pow(coef.denominator, -1, P) % P
            Yp = self.mul(Yp, Y)
            R = self.add(R, self.scal(c, Yp))
        return R
