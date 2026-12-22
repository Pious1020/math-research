"""Replay the six-point, arity-four certificates from the JSON files alone."""
from itertools import permutations, combinations, product
from pathlib import Path
from functools import cache
from collections import Counter
import json

HERE = Path(__file__).resolve().parent
counts = Counter()


def require(ok, context):
    if not ok:
        raise ValueError(context)


@cache
def sets(n, k):
    return tuple(combinations(range(n), k))


def pack(values):
    return sum(bit << i for i, bit in enumerate(values))


def read(table, index):
    return (table >> index) & 1


def relabel_indices(order):
    index = {a: i for i, a in enumerate(sets(6, 4))}
    for q in combinations(order, 4):
        parity = sum(a > b for a, b in combinations(q, 2)) % 2
        yield index[tuple(sorted(q))], parity


def orbits():
    # Compute directly from all permutations, including their signs.
    actions = [tuple(relabel_indices(p)) for p in permutations(range(6))]
    labels, reps, pc = {}, [], []
    for word in range(32768):
        if word in labels:
            continue
        orbit = {pack(read(word, i) ^ e for i, e in action)
                 for action in actions}
        require(min(orbit) == word and not labels.keys() & orbit, word)
        if all((c & 63) not in (0,63) for c in orbit):
            pc.append(len(reps))
        labels.update(dict.fromkeys(orbit, len(reps)))
        reps.append(word)
    require(len(reps) == 68 and pc == list(range(60,68)), (len(reps),pc))
    print(len(labels), 'orientations in', len(reps), 'orbits. Pair-cancelling', pc)
    return tuple(labels[i] for i in range(32768))


def get_table(name):
    body = json.loads((HERE / (name + '.json')).read_text())
    return {int(k): v for k, v in body.items()}


def shape(kind, n):
    # For each shape, restrict to its triples and quartets in lexicographic
    # order. Index the resulting small shapes independently of the search.
    if kind == 'graphs':
        edges = dict(zip(sets(n, 2),range(n*(n-1)//2)))
        def project(q, G):
            return pack(read(G, edges[e]) for e in combinations(q, 2))
        for G in range(1 << len(edges)):
            yield G, tuple(project(q,G) for q in sets(n,3)), tuple(
                project(q,G) for q in sets(n,4))
    elif kind == 'permutations':
        ranks = {p:i for k in (3,4) for i,p in enumerate(permutations(range(k)))}
        for p in permutations(range(n)):
            def projected(k):
                for q in combinations(p,k):
                    yield ranks[tuple(sum(t<a for t in q) for a in q)]
            yield (pack(a>b for a,b in combinations(p,2)),
                   tuple(projected(3)),tuple(projected(4)))
    else:
        raise ValueError(kind)


def structured(labels, kind, data):
    for t,(u,v,H) in data.items():
        require(u != v and 0<=u<256 and 0<=v<256 and 0<=H<2**64,t)
        if kind == 'permutations':
            require(max(u,v)<64 and H<2**24,t)
        responses = set()
        for edges, triples, (q,) in shape(kind,4):
            # a,b,0,1,2,3 gives 6 joint, 4+4 rooted and 1 base bit.
            word = pack(read(L,j) for L in (u,v) for j in triples) << 6
            word |= read(H,q) << 14
            for f in range(4):
                joint = pack(read(f,read(edges,i)) for i in range(6))
                if labels[word | joint] == t:
                    responses.add(f)
        require(responses == set(range(4)), (kind,t,responses))
        counts[kind+' forced responses'] += len(responses)
        for _, triples, quads in shape(kind,5):
            word = pack(read(H,i) for i in quads) << 10
            for link in (u,v):
                rooted = word | pack(read(link,i) for i in triples)
                require(labels[rooted] != t,(t,'root',rooted))
                counts[kind+' roots'] += 1
    distinct = {H for _,_,H in data.values()}
    for _,_,quads in shape(kind,6):
        for H in distinct:
            result = labels[pack(read(H,i) for i in quads)]
            require(result not in data or data[result][2]!=H, (kind,result,'base'))
            counts[kind+' bases'] += 1
    print(kind, sorted(data))


def configurations(n):
    # Blocks meeting these n vertices in four or three points. Apply the
    # sparsity inequality to every subset, including the whole vertex set.
    V = tuple(range(n))
    tests = [set(S) for i in range(3,n+1) for S in combinations(V,i)]
    for a in range((n-2)//2+1):
        for full in combinations(sets(n,4),a):
            for b in range(n-1-2*a):
                for part in combinations(sets(n,3),b):
                    blocks = tuple(map(set,full+part))
                    if all(sum(max(0,len(B & S)-2) for B in blocks)
                           <= len(S)-2 for S in tests):
                        marked = set(part)
                        for q in full:
                            marked.update(combinations(q,3))
                        patterns = {}
                        for q in sets(n,4):
                            if q in full:
                                continue
                            z = pack(tr in marked for tr in combinations(q,3))
                            require(z.bit_count() <= 2,(full,part,q,z))
                            patterns[q]=[i for i in range(16) if i.bit_count()<=2].index(z)
                        yield full,part,patterns


def sparse(labels, data):
    for t,(law,a,b,U,V,p,q) in data.items():
        require(p == q == 15 and 0<=law<2048, t)
        require(a in (0,1) and b in (0,1),('defaults',t))
        require(a!=b or U[1]!=U[2] or V[1]!=V[2],('identification',t))
        for tag,(h,A,B) in enumerate((U,V)):
            require(len(A)==len(B)==4 and all(x in (0,1) for x in A+B+[h]),
                    ('tag format',t,tag))
            word = pack([tag]*6+A+B+[h])
            require(labels[word] == t, ('tag',t,tag,word))
            counts['sparse forced tags'] += 1
    for n in (5,6):
        for full,part,patterns in configurations(n):
            counts['sparse shapes on '+str(n)] += 1
            for t,(law,a,b,U,V,_,_) in data.items():
                background = {q:read(law,i) for q,i in patterns.items()}
                for blocks in product((U,V),repeat=len(full)):
                    base = background | {q:f[0] for q,f in zip(full,blocks)}
                    code = pack(base[q] for q in sets(n,4))
                    if n == 6:
                        require(labels[code]!=t, ('base',t,code,full,part))
                        counts['sparse bases'] += 1
                        continue
                    for side,default in enumerate((a,b),1):
                        link = dict.fromkeys(sets(5,3),default)
                        for q,f in zip(full,blocks):
                            link.update(zip(combinations(q,3),f[side]))
                        for d in product(set(U[side]+V[side]),repeat=len(part)):
                            link.update(zip(part,d))
                            result = (code<<10) | pack(link[q] for q in sets(5,3))
                            require(labels[result]!=t, ('root',t,result,full,part))
                            counts['sparse roots'] += 1
    print('sparse',sorted(data))


def words(labels, data):
    # Letters 0 and 1 are the two types of ordinary points. Use special
    # points a,b,z, in this order, before the ordinary points.
    for t,(H,A,B,Z,AZ,BZ) in data.items():
        tables = {'':H,'a':A,'b':B,'z':Z,'az':AZ,'bz':BZ}
        require(A!=B or AZ!=BZ, ('links coincide',t))
        for prefix, table in tables.items():
            require(0<=table<1<<(1<<(4-len(prefix))),prefix)

        def induced(prefix,letters):
            # A word describes distinct ordinary points even if letters repeat.
            vertices = tuple(prefix)+letters
            require(len(vertices)==6,vertices)
            def bit(q):
                key = ''.join(i for i in q if isinstance(i,str))
                idx = 0
                for x in q:
                    if isinstance(x,int):
                        idx = 2*idx+x
                return read(tables[key],idx)
            return pack(bit(q) for q in combinations(vertices,4))

        for prefix in ('','a','b','z','az','bz'):
            for w in product((0,1),repeat=6-len(prefix)):
                require(labels[induced(prefix,w)]!=t,('side',t,prefix,w))
                counts['word sides'] += 1
        for outer,inner in product(range(16),range(4)):
            tables['ab'],tables['abz'] = outer,inner
            require(any(labels[induced(prefix,w)]==t
                        for prefix in ('ab','abz')
                        for w in product((0,1),repeat=6-len(prefix))),
                    ('completion',t,outer,inner))
            counts['word forced responses'] += 1
    print('words',sorted(data))


def main():
    labels = orbits()
    rules=get_table('rules')
    sparse(labels,rules)
    verified=set(rules)
    for kind in ('graphs','permutations'):
        data=get_table(kind)
        structured(labels,kind,data)
        require(verified.isdisjoint(data),'duplicates')
        verified.update(data)
    data=get_table('words')
    words(labels,data)
    require(verified.isdisjoint(data),'duplicates')
    verified.update(data)
    print('Counters',dict(sorted(counts.items())))
    print('Distinct obstructions',len(verified))
    print('Unclassified',sorted(set(range(60))-verified))
    require(verified==set(range(60)),'coverage')
    print('PASS')


if __name__ == '__main__':
    main()
