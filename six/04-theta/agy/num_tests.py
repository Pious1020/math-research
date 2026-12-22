import numpy as np
from scipy.optimize import linprog
import time

def solve_theta_even(n, eps):
    """Exact theta(G_n) for even n=2m using frequency-domain primal LP.
    eps: length m array of +/-1, eps[d-1] = a_d (d=1..m).
    Edge iff eps_d == -1 (xi_d == 1).
    """
    m = n // 2
    mult = np.array([1.0] + [2.0]*(m-1) + [1.0])
    c = np.zeros(m + 1)
    c[0] = -float(n)
    rows = [mult]
    rhs = [1.0]
    ks = np.arange(m + 1)
    for d in range(1, m + 1):
        if eps[d - 1] == -1:
            rows.append(mult * np.cos(2.0 * np.pi * d * ks / n))
            rhs.append(0.0)
    res = linprog(c, A_eq=np.array(rows), b_eq=np.array(rhs), bounds=(0, None), method='highs')
    if not res.success:
        raise RuntimeError(res.message)
    return -res.fun, res.x

def make_K0_even(n, eps):
    """Build real even-subspace representation or full K0 = (1/n) F diag(a) F^*."""
    m = n // 2
    a = np.zeros(n)
    for d in range(1, m):
        a[d] = eps[d - 1]
        a[n - d] = eps[d - 1]
    a[m] = eps[m - 1]
    # First row of circulant matrix K0: (1/n) F a
    # Since a is real even, (K0)_{0, k} = (1/n) sum_d a_d cos(2pi k d / n)
    # Using FFT: np.fft.fft(a).real / n
    row0 = np.fft.fft(a).real / n
    # K0[j, k] = row0[(j - k) % n]
    idx = (np.arange(n)[:, None] - np.arange(n)[None, :]) % n
    return row0[idx], a, row0

def solve_interior_fp(n, eps, tau=0.2, tol=1e-11, max_iter=200):
    """Solve f = K0 Phi_tau(f) with J f = 0 via damped Newton's method on the even subspace."""
    m = n // 2
    K0, a, row0 = make_K0_even(n, eps)
    # Weights w_0 = 1, w_k = tau/n for k != 0
    w = np.full(n, tau / n)
    w[0] = 1.0
    # Wait: even subspace has dimension m+1, with multiplicity [1, 2, ..., 2, 1].
    mult = np.array([1.0] + [2.0]*(m-1) + [1.0])
    # Fold K0 onto reduced coordinates u_0..u_m:
    # (K0 v)_j = sum_{k=0}^m Kred[j, k] v_k
    Kred = np.zeros((m + 1, m + 1))
    for j in range(m + 1):
        Kred[j, 0] = K0[j, 0]
        Kred[j, m] = K0[j, m]
        for k in range(1, m):
            Kred[j, k] = K0[j, k] + K0[j, n - k]
    wred = np.full(m + 1, tau / n)
    wred[0] = 1.0

    # Solve F(f) = f - Kred * sqrt(f^2 + 4*wred) = 0 by Newton's method
    f = np.zeros(m + 1)
    for it in range(max_iter):
        phi = np.sqrt(f * f + 4.0 * wred)
        res = f - Kred @ phi
        err = np.linalg.norm(res * np.sqrt(mult))
        if err < tol:
            break
        dphi = f / phi
        J = np.eye(m + 1) - Kred * dphi[None, :]
        step = np.linalg.solve(J, -res)
        # Backtracking line search
        alpha = 1.0
        while alpha > 1e-6:
            f_new = f + alpha * step
            phi_new = np.sqrt(f_new * f_new + 4.0 * wred)
            res_new = f_new - Kred @ phi_new
            err_new = np.linalg.norm(res_new * np.sqrt(mult))
            if err_new < err:
                break
            alpha *= 0.5
        f = f_new
    energy = float(np.sum(mult * f * f))
    p = 0.5 * (np.sqrt(f * f + 4.0 * wred) + f)
    q = 0.5 * (np.sqrt(f * f + 4.0 * wred) - f)
    jf = float(np.sum(mult * f))
    return f, p, q, energy, jf, err, it

def run():
    rng = np.random.default_rng(2026)

    print("=== 1. Verify even-n interior fixed point & theta bounds ===")
    for n in [6, 12, 24, 60]:
        m = n // 2
        tau = 0.2
        W = 1.0 + tau * (1.0 - 1.0 / n)
        eps = rng.choice([-1, 1], size=m)
        theta, _ = solve_theta_even(n, eps)
        f, p, q, energy, jf, err, it = solve_interior_fp(n, eps, tau=tau)
        X = theta / np.sqrt(n)
        lo = p[0] / np.sqrt(W)
        hi = p[0] * np.sqrt(W)
        print(f"n={n:3d} eps_m={eps[-1]:+d} err={err:.2e} jf={jf:.2e} "
              f"lo={lo:.4f} <= X={X:.4f} <= hi={hi:.4f}  "
              f"f0={f[0]:+.4f}  sqrt(n)*fm={np.sqrt(n)*f[m]:+.4f}  ||f||^2={energy:.4f}")

    print("\n=== 2. Check antipodal bit coupling: flip eps_m with other bits fixed ===")
    for n in [30, 60, 120]:
        m = n // 2
        trials = 150 if n <= 60 else 80
        diffs_log = []
        diffs_ratio = []
        d_f0 = []
        d_fm = []
        d_en = []
        vals_p = []
        vals_m = []
        for _ in range(trials):
            eps_base = rng.choice([-1, 1], size=m-1)
            eps_plus = np.append(eps_base, 1)
            eps_minus = np.append(eps_base, -1)
            tp, _ = solve_theta_even(n, eps_plus)
            tm, _ = solve_theta_even(n, eps_minus)
            vals_p.append(tp / np.sqrt(n))
            vals_m.append(tm / np.sqrt(n))
            diffs_log.append(np.log(tp) - np.log(tm))
            diffs_ratio.append((tp - tm) / np.sqrt(n))
            if n <= 60:
                fp, _, _, enp, _, _, _ = solve_interior_fp(n, eps_plus, tau=0.2)
                fm, _, _, enm, _, _, _ = solve_interior_fp(n, eps_minus, tau=0.2)
                d_f0.append(abs(fp[0] - fm[0]))
                d_fm.append(np.sqrt(n) * abs(fp[m] - fm[m]))
                d_en.append(abs(enp - enm))
        print(f"n={n:3d} (paired={trials}): "
              f"E[X|eps_m=+1]={np.mean(vals_p):.4f}, E[X|eps_m=-1]={np.mean(vals_m):.4f}, "
              f"mean(dX)={np.mean(diffs_ratio):+.4f} (SE={np.std(diffs_ratio)/np.sqrt(trials):.4f}), "
              f"rms(dlog)={np.sqrt(np.mean(np.square(diffs_log))):.4f}")
        if n <= 60:
            print(f"       mean|df0|={np.mean(d_f0):.4f}, mean(sqrt(n)|dfm|)={np.mean(d_fm):.4f}, mean|d||f||^2|={np.mean(d_en):.4f}")

    print("\n=== 3. Mode-by-mode variance n*E[f_k^2] at self-inverse vs generic modes (tau=0.2) ===")
    for n in [20, 40, 80]:
        m = n // 2
        trials = 150 if n <= 40 else 80
        f0s = []
        fms = []
        fgs = []
        ens = []
        f0_m_cov = []
        for _ in range(trials):
            eps = rng.choice([-1, 1], size=m)
            f, _, _, en, _, _, _ = solve_interior_fp(n, eps, tau=0.2)
            f0s.append(f[0])
            fms.append(f[m])
            fgs.extend(f[1:m])
            ens.append(en)
            f0_m_cov.append(f[0] * np.sqrt(n) * f[m])
        print(f"n={n:3d}: E[f0^2]={np.mean(np.square(f0s)):.4f}, "
              f"n*E[fm^2]={n*np.mean(np.square(fms)):.4f}, "
              f"n*E[f_gen^2]={n*np.mean(np.square(fgs)):.4f}, "
              f"E[||f||^2]={np.mean(ens):.4f}, "
              f"E[f0*sqrt(n)*fm]={np.mean(f0_m_cov):+.4f}")

    print("\n=== 4. Compare n odd vs even E[||f||^2] and E[f0^2] at tau=0.2 ===")
    for n in [41, 42, 81, 82]:
        tau = 0.2
        trials = 100
        f0s, ens = [], []
        if n % 2 == 1:
            m = (n - 1) // 2
            for _ in range(trials):
                eps = rng.choice([-1, 1], size=m)
                a = np.zeros(n)
                for d in range(1, m + 1):
                    a[d] = eps[d-1]; a[n-d] = eps[d-1]
                row0 = np.fft.fft(a).real / n
                idx = (np.arange(n)[:, None] - np.arange(n)[None, :]) % n
                K0 = row0[idx]
                mult = np.array([1.0] + [2.0]*m)
                Kred = np.zeros((m+1, m+1))
                for j in range(m+1):
                    Kred[j, 0] = K0[j, 0]
                    for k in range(1, m+1):
                        Kred[j, k] = K0[j, k] + K0[j, n-k]
                wred = np.full(m+1, tau/n); wred[0] = 1.0
                f = np.zeros(m+1)
                for _ in range(100):
                    phi = np.sqrt(f*f + 4*wred)
                    res = f - Kred @ phi
                    if np.linalg.norm(res * np.sqrt(mult)) < 1e-11:
                        break
                    J = np.eye(m+1) - Kred * (f/phi)[None, :]
                    step = np.linalg.solve(J, -res)
                    alpha = 1.0
                    err0 = np.linalg.norm(res * np.sqrt(mult))
                    while alpha > 1e-6:
                        fn = f + alpha*step
                        rn = fn - Kred @ np.sqrt(fn*fn + 4*wred)
                        if np.linalg.norm(rn * np.sqrt(mult)) < err0:
                            break
                        alpha *= 0.5
                    f = fn
                f0s.append(f[0])
                ens.append(float(np.sum(mult * f * f)))
        else:
            m = n // 2
            for _ in range(trials):
                eps = rng.choice([-1, 1], size=m)
                f, _, _, en, _, _, _ = solve_interior_fp(n, eps, tau=tau)
                f0s.append(f[0])
                ens.append(en)
        print(f"n={n:3d} ({'odd ' if n%2 else 'even'}): E[f0^2]={np.mean(np.square(f0s)):.4f}, E[||f||^2]={np.mean(ens):.4f}")

if __name__ == "__main__":
    t0 = time.time()
    run()
    print(f"\nElapsed: {time.time()-t0:.2f}s")
