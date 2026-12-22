"""Independent Singular verification of the 157 projective-first cases.

Uses an independent polynomial derivation (does NOT import weighted.py or projective.py),
independent prime, independent monomial ordering, and independent elimination order.
"""
from collections import defaultdict
import concurrent.futures as cf
import json
import math
import subprocess
import sys
import time
from pathlib import Path

PARENT = Path('/Users/piousvir/Documents/math/five/04-casas')
OUTDIR = Path('/Users/piousvir/Documents/math/five/04-casas/agy-review')
SINGULAR = '/tmp/five-deps-20261219/alg/bin/Singular'


def parse(t):
    return (0, 1) + tuple(map(int, t))


def poly_add(a, b):
    res = defaultdict(int, a)
    for e, c in b.items():
        v = res[e] + c
        if v:
            res[e] = v
        elif e in res:
            del res[e]
    return dict(res)


def poly_mul_var(a, var_idx, power):
    if not a:
        return {}
    if var_idx == -2:
        return {} if power > 0 else dict(a)
    if var_idx == -1 or power == 0:
        return dict(a)
    return {e[:var_idx] + (e[var_idx] + power,) + e[var_idx + 1:]: c for e, c in a.items()}


def poly_scale(a, s):
    return {} if s == 0 or not a else {e: c * s for e, c in a.items()}


def indep_rems(w, witness_order=None):
    """Derive P(x), F(x)=P(x)/x^d, and successive synthetic remainders over Z."""
    r = max(w) - 1
    one = {(0,) * r: 1}
    C = [{} for _ in range(13)]
    C[12] = one
    for i in range(1, 11):
        k = 12 - i
        lbl = w[i]
        var_idx = -2 if lbl == 0 else (-1 if lbl == 1 else lbl - 2)
        acc = {}
        for m in range(k + 1, 13):
            coeff = math.comb(m, k)
            acc = poly_add(acc, poly_scale(poly_mul_var(C[m], var_idx, m - k), coeff))
        C[k] = poly_scale(acc, -1)
    C[1] = {}
    C[0] = {}
    d = 12 - max(i for i in range(1, 11) if w[i] != 0)
    assert all(not C[m] for m in range(d))
    F = [C[m] for m in range(12, d - 1, -1)]
    if witness_order is None:
        witness_order = list(range(2, r + 2))
    eqs = []
    cur = F
    for j in witness_order:
        var_idx = -1 if j == 1 else j - 2
        q = [dict(cur[0])]
        for f in cur[1:]:
            q.append(poly_add(poly_mul_var(q[-1], var_idx, 1), f))
        rem = q.pop()
        eqs.append(rem)
        cur = q
    return eqs, r


def monom_str(e, var_names):
    parts = []
    for vn, p in zip(var_names, e):
        if p == 1:
            parts.append(vn)
        elif p > 1:
            parts.append(f'{vn}^{p}')
    return '*'.join(parts)


def poly_to_singular(f, q, var_names, homog_deg=None, z_name='z'):
    terms = []
    for e, c in f.items():
        cq = c % q
        if cq == 0:
            continue
        m = monom_str(e, var_names)
        if homog_deg is not None:
            deg = sum(e)
            if deg < homog_deg:
                zp = z_name if homog_deg - deg == 1 else f'{z_name}^{homog_deg - deg}'
                m = f'{m}*{zp}' if m else zp
        terms.append(f'{cq}*{m}' if m else str(cq))
    return '+'.join(terms) if terms else '0'


def build_script(t, q, order_type, rev_vars, rev_elim, mode, algo='std'):
    w = parse(t)
    r = max(w) - 1
    # Witness elimination order:
    # rev_elim=False: [1, 2, 3, ..., r+1]
    # rev_elim=True:  [r+1, r, ..., 2, 1] (completely reversed, 1 last!)
    worder = (list(range(r + 1, 1, -1)) + [1]) if rev_elim else ([1] + list(range(2, r + 2)))
    eqs, _ = indep_rems(w, witness_order=worder)
    assert all(eqs), f"Zero Z-equation in {t}"

    var_names = [f'x{i}' for i in range(2, r + 2)]
    ring_vars = list(reversed(var_names)) if rev_vars else list(var_names)
    aff_list, inf_list, hom_list = [], [], []
    deg_drop = 0
    for f in eqs:
        d = max(map(sum, f))
        top = {e: c for e, c in f.items() if sum(e) == d}
        if all(c % q == 0 for c in top.values()):
            deg_drop += 1
        aff_list.append(poly_to_singular(f, q, var_names))
        inf_list.append(poly_to_singular(top, q, var_names))
        hom_list.append(poly_to_singular(f, q, var_names, homog_deg=d, z_name='z'))

    lines = ['option(redSB);']
    if mode == 'two':
        lines.append(f'ring R={q},({",".join(ring_vars)}),{order_type};')
        lines.append(f'ideal I={",".join(inf_list)};')
        lines.append(f'ideal J={algo}(I);')
        lines.append(f'print("{t} INF "+string(vdim(J))+" "+string(size(J)));')
        lines.append(f'ideal A={",".join(aff_list)};')
        lines.append(f'ideal B={algo}(A);')
        lines.append(f'print("{t} AFF "+string(vdim(B))+" "+string(size(B)));')
    elif mode == 'hom':
        lines.append(f'ring R={q},({",".join(ring_vars)},z),{order_type};')
        lines.append(f'ideal H={",".join(hom_list)};')
        lines.append(f'ideal J={algo}(H);')
        lines.append(f'print("{t} HOM "+string(vdim(J))+" "+string(size(J)));')
    else:
        raise ValueError(mode)
    lines.append('kill R;')
    lines.append('quit;')
    return '\n'.join(lines) + '\n', deg_drop


def run_one(args):
    t, q, order_type, rev_vars, rev_elim, mode, algo, timeout = args
    script, deg_drop = build_script(t, q, order_type, rev_vars, rev_elim, mode, algo)
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            [SINGULAR, '-q'],
            input=script,
            text=True,
            capture_output=True,
            timeout=timeout,
            check=True,
        )
        dt = round(time.monotonic() - t0, 3)
        out_lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        if mode == 'two':
            ok = (
                len(out_lines) == 2
                and out_lines[0].startswith(f'{t} INF ')
                and int(out_lines[0].split()[2]) >= 0
                and out_lines[1] == f'{t} AFF 0 1'
            )
        else:
            # For homogeneous ideal H in k[x_2..x_{r+1}, z]:
            # vdim(std(H)) >= 0 means finite-dimensional quotient => V(H) = {0} => empty in P^r!
            ok = (
                len(out_lines) == 1
                and out_lines[0].startswith(f'{t} HOM ')
                and int(out_lines[0].split()[2]) >= 0
            )
        return dict(t=t, r=max(parse(t))-1, ok=ok, dt=dt, out=out_lines, deg_drop=deg_drop, err=proc.stderr.strip())
    except Exception as e:
        dt = round(time.monotonic() - t0, 3)
        return dict(t=t, r=max(parse(t))-1, ok=False, dt=dt, out=[], deg_drop=deg_drop, err=str(e)[:200])


def main():
    mode = sys.argv[1]        # 'two' or 'hom'
    q = int(sys.argv[2])      # prime
    order_type = sys.argv[3]  # 'dp' or 'Dp'
    rev_vars = bool(int(sys.argv[4]))
    rev_elim = bool(int(sys.argv[5]))
    algo = sys.argv[6]        # 'std' or 'slimgb'
    tag = sys.argv[7]
    timeout = int(sys.argv[8]) if len(sys.argv) > 8 else 120
    cases = sys.argv[9:]

    pf = json.loads((PARENT / 'proof' / 'projective-first.json').read_text())
    if not cases:
        cases = sorted(pf.keys(), key=lambda t: (max(parse(t)), t))

    print(f"RUN tag={tag} mode={mode} q={q} ord={order_type} rev_vars={rev_vars} rev_elim={rev_elim} algo={algo} n={len(cases)}", flush=True)
    jobs = [(t, q, order_type, rev_vars, rev_elim, mode, algo, timeout) for t in cases]
    results = []
    t_start = time.monotonic()
    with cf.ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(run_one, j) for j in jobs]
        for fut in cf.as_completed(futs):
            res = fut.result()
            results.append(res)
            status = 'PASS' if res['ok'] else 'FAIL'
            print(f"  {status} {res['t']} (r={res['r']}) {res['dt']}s {res['out']} dd={res['deg_drop']} {res['err']}", flush=True)

    results.sort(key=lambda x: x['t'])
    out_path = OUTDIR / f'rerun_{tag}.json'
    out_path.write_text(json.dumps(results, indent=2) + '\n')
    n_pass = sum(r['ok'] for r in results)
    n_fail = len(results) - n_pass
    tot = round(time.monotonic() - t_start, 2)
    print(f"SUMMARY tag={tag}: {n_pass}/{len(results)} PASS, {n_fail} FAIL, wall={tot}s -> {out_path}", flush=True)


if __name__ == '__main__':
    main()
