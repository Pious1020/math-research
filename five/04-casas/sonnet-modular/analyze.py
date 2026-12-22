# analyze.py -- aggregate search/brute outputs into results.json + sympy verification of every orbit representative.
import re, json, glob, os, sys, collections
from sympy import symbols, Poly, binomial
x = symbols('x')
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')

def parse(path):
    sols, summ = [], None
    for line in open(path):
        if line.startswith('SOL'):
            d = dict(t.split('=') for t in line.split()[1:])
            d['R'] = [int(v) for v in d['R'].split(',')]
            d['size'] = int(d['size']); d['stab'] = int(d['stab'])
            if 'j' in d: d['j'] = int(d['j'])
            sols.append(d)
        elif line.startswith('SUM'):
            summ = dict(t.split('=') for t in line.split()[1:])
    return sols, summ

def profile(R):
    c = collections.Counter(R)
    return tuple(sorted(c.values(), reverse=True))

def poly(R, p):
    f = Poly(1, x, modulus=p)
    for r in R: f *= Poly(x - r, x, modulus=p)
    return f

def sympy_verify(R, p):
    """True iff f=prod(x-r) over GF(p) is nontrivial and for each k=1..11 gcd(f, D^k f) (Hasse) has degree>=1."""
    f = poly(R, p)
    if len(set(R)) < 2: return False
    c = [int(v) % p for v in f.all_coeffs()[::-1]]   # c[i] coeff of x^i
    for k in range(1, 12):
        d = Poly(sum((int(binomial(i, k)) % p) * c[i] * x**(i - k) for i in range(k, 13)), x, modulus=p)
        if d.is_zero: continue          # D^k f == 0 : gcd = f, shares every root
        if f.gcd(d).degree() < 1: return False
    return True

def fmt(R):
    c = collections.Counter(R)
    return ' '.join(f"(x-{a})^{m}" if m > 1 else f"(x-{a})" for a, m in sorted(c.items()))

res = {'trace_zero_normalized': {}, 'small_prime_affine': {}}
verify_log = []
for path in sorted(glob.glob(f'{OUT}/search_p*.txt'), key=lambda s: int(re.search(r'p(\d+)', s).group(1))):
    p = int(re.search(r'p(\d+)\.txt', path).group(1))
    sols, summ = parse(path)
    if summ is None: continue
    prof = collections.defaultdict(lambda: [0, 0])
    byj = collections.defaultdict(int)
    for s in sols:
        prof[profile(s['R'])][0] += 1; prof[profile(s['R'])][1] += s['size']; byj[s['j']] += 1
    tim = open(path.replace('.txt', '.time')).read().split('real')[1].split()[0] if os.path.exists(path.replace('.txt', '.time')) else None
    nver = 0
    for s in sols:
        ok = sympy_verify(s['R'], p) if p <= 71 else None
        # also verify a random scaling image
        lam = 2 if p > 2 else 1
        ok2 = sympy_verify(sorted((lam * r) % p for r in s['R']), p) if p <= 71 else None
        verify_log.append((p, s['R'], ok, ok2)); nver += bool(ok and ok2)
    res['trace_zero_normalized'][p] = {
        'scaling_orbits': int(summ['orbits']), 'tracezero_solutions': int(summ['total_tracezero_solutions']),
        'translation_orbits_total_affine_solutions': int(summ['total_tracezero_solutions']) * p,
        'by_j': dict(sorted(byj.items())), 'seconds': tim,
        'profiles': {','.join(map(str, k)): {'orbits': v[0], 'polys': v[1]} for k, v in sorted(prof.items(), key=lambda kv: (-kv[1][0], kv[0]))},
        'num_distinct_roots_range': [min(len(set(s['R'])) for s in sols), max(len(set(s['R'])) for s in sols)] if sols else None,
        'sympy_verified_reps': nver, 'reps': len(sols), 'counters': summ,
        'examples': [{'roots': s['R'], 'factored': fmt(s['R']), 'j': s['j'], 'orbit_size': s['size'], 'stab': s['stab'],
                      'expanded_mod_p': str(poly(s['R'], p).as_expr()) if p <= 71 else None} for s in sols[:3]],
        'all_orbit_reps_canon': [s['canon'] for s in sols],
    }
for path in sorted(glob.glob(f'{OUT}/brute_affine_p*.txt'), key=lambda s: int(re.search(r'p(\d+)', s).group(1))):
    p = int(re.search(r'p(\d+)\.txt', path).group(1)); sols, summ = parse(path)
    prof = collections.defaultdict(lambda: [0, 0]); nver = 0
    for s in sols:
        prof[profile(s['R'])][0] += 1; prof[profile(s['R'])][1] += s['size']
        nontriv = len(set(s['R'])) > 1
        if nontriv: nver += sympy_verify(s['R'], p)
    res['small_prime_affine'][p] = {'summary': summ, 'nontrivial_affine_orbits': sum(1 for s in sols if len(set(s['R'])) > 1),
        'profiles': {','.join(map(str, k)): v for k, v in sorted(prof.items())}, 'sympy_verified_nontrivial_reps': nver,
        'reps': [{'roots': s['R'], 'factored': fmt(s['R']), 'orbit_size': s['size']} for s in sols]}
bad = [v for v in verify_log if not (v[2] and v[3])]
res['sympy_all_ok'] = not bad and all(v['sympy_verified_nontrivial_reps'] == v['nontrivial_affine_orbits'] for v in res['small_prime_affine'].values())
res['sympy_failures'] = bad
json.dump(res, open(os.path.join(OUT, '..', 'results.json'), 'w'), indent=1)
for p, v in res['trace_zero_normalized'].items():
    print(p, 'orbits', v['scaling_orbits'], 'sols', v['tracezero_solutions'], 'j', v['by_j'], 'verified', v['sympy_verified_reps'], '/', v['reps'], 't', v['seconds'])
for p, v in res['small_prime_affine'].items():
    print('affine', p, v['summary'], 'nontriv orbits', v['nontrivial_affine_orbits'], 'verified', v['sympy_verified_nontrivial_reps'])
print('sympy_all_ok', res['sympy_all_ok'])
