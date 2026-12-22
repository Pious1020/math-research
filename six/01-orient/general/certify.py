"""Build positive orientation witnesses. The separate verifier does not use search."""
import json
from pathlib import Path
from kernel import components, strong, attach, it
from routes import demands, score


def record(g, o):
    return [g.n, g.edges, g.multi, o]


def generate():
    stage1 = []
    stage2 = []
    remaining = []
    for g in sorted(set(components())):
        orientations = [o for o, dist in strong(g) if max(map(max, dist)) <= g.n-2]
        if not orientations:
            remaining.append(g)
        stage1.append(record(g, orientations[0] if orientations else None))

    branches = [g for g in remaining if not g.multi]
    combined = set(remaining)
    for root in remaining:
        if len(root.multi) < 2:
            combined.update(attach(root, branch) for branch in branches)
        if root.n == 1:
            combined.update(attach(attach(root, a), b)
                            for a,b in it.combinations_with_replacement(branches, 2))

    for g in sorted(combined):
        if g.n < 4:
            continue
        def rank(pair):
            o,m = pair
            d = demands(o,m)
            return (bool(d), score(g,d), d)
        o, _ = min(strong(g), key=rank)
        stage2.append(record(g, o))
    return [stage1, stage2]


if __name__ == "__main__":
    data = generate()
    Path(__file__).with_name("witnesses.json").write_text(json.dumps(data, separators=(',',':')) + "\n")
    print("component rows, complete rows", *(len(part) for part in data))
