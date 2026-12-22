"""Shared helpers: cube oracle (C), unit orbits, divisors, diag rows."""
import ctypes, os, math, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))

def build_lib():
    src = os.path.join(HERE, 'cubefind2.c'); so = os.path.join(HERE, 'libcubefind2.so')
    if (not os.path.exists(so)) or os.path.getmtime(so) < os.path.getmtime(src):
        subprocess.check_call(['cc', '-O2', '-shared', '-fPIC', '-o', so, src])
    return so

WORDS = 16   # supports m <= 1024
def load_lib():
    lib = ctypes.CDLL(build_lib())
    lib.find_cubes.restype = ctypes.c_int
    lib.find_cubes.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_int,
                               ctypes.POINTER(ctypes.c_uint64), ctypes.c_long, ctypes.c_uint64, ctypes.POINTER(ctypes.c_int)]
    return lib

_lib = None
def find_cubes(m, d, Bset, maxout=48, maxnodes=10**11, seed=1):
    """Exact DFS. Returns (list of python-int masks of nonempty sum sets, status). status 0 = exhausted (no more)."""
    global _lib
    if _lib is None: _lib = load_lib()
    assert m <= 64 * WORDS
    bm = 0
    for b in Bset: bm |= 1 << b
    nw = (m + 63) // 64
    arr = (ctypes.c_uint64 * nw)(*[(bm >> (64 * i)) & ((1 << 64) - 1) for i in range(nw)])
    buf = (ctypes.c_uint64 * (WORDS * maxout))()
    st = ctypes.c_int(0)
    n = _lib.find_cubes(m, d, arr, maxout, buf, maxnodes, seed, ctypes.byref(st))
    res = []
    for i in range(n):
        v = 0
        for j in range(WORDS): v |= buf[i * WORDS + j] << (64 * j)
        res.append(v)
    return res, st.value

def units(m):
    return [u for u in range(1, m) if math.gcd(u, m) == 1] or [1]

def mask_bits(v):
    out = []; i = 0
    while v:
        low = v & -v
        i = low.bit_length() - 1
        out.append(i); v ^= low
    return out

def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]

def K_of(m, d=6):
    """max |B| for a counterexample: |B| < m/d"""
    return -(-m // d) - 1
