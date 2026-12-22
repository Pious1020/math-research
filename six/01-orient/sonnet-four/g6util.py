
def encode_g6(n, edges):
    es = set((min(u, v), max(u, v)) for u, v in edges)
    bits = []
    for v in range(1, n):
        for u in range(v):
            bits.append(1 if (u, v) in es else 0)
    while len(bits) % 6: bits.append(0)
    out = chr(63 + n)
    for i in range(0, len(bits), 6):
        val = 0
        for b in bits[i:i+6]: val = (val << 1) | b
        out += chr(63 + val)
    return out
