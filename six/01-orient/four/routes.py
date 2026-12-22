"""Independent worst-case directed-distance check for the low-vertex attachments.

A capital denotes a contact, * denotes an arbitrary further core vertex.
Different contacts are kept separate in the worst case. Identifying them only
shortens distances, provided that opposite contacts of one vertex stay distinct.
Upper bounds supplied by core orientations are weighted arcs, not extra edges.
"""
from itertools import product


def check(name, low, arcs, diameter=2, close=()):
    vertices = sorted(set(low + arcs.replace(" ", "") + "*"))
    bound = {(i, j): (0 if i == j else diameter if i not in low and j not in low else 99)
             for i, j in product(vertices, repeat=2)}
    directed = {(u, v) for word in arcs.split() for u, v in zip(word, word[1:])}
    assert not any((v, u) in directed for u, v in directed)
    for i, j in directed:
        bound[i, j] = 1
    for i, j, value in close:
        for u, v in product(vertices, repeat=2):
            if (u == i or i == "+" and u not in low) and (v == j or j == "+" and v not in low):
                bound[u, v] = min(value, bound[u, v])
    for k, i, j in product(vertices, repeat=3):
        bound[i, j] = min(bound[i, j], bound[i, k] + bound[k, j])
    worst = max(bound.values())
    assert worst <= 4, (name, [(pair, d) for pair, d in bound.items() if d > 4])
    print(name, worst)


if __name__ == "__main__":
    check("one low", "x", "AxB", 3)
    check("two paired", "xy", "AxB CyD", 3, [("B","C",2), ("D","A",2)])
    check("two triangle", "xy", "yxAyB", 3, [("+","y",3)])
    check("pendant triangle", "xy", "AxyA", 4, [("+","A",2), ("A","+",2)])
    check("three with two ports each", "xyz", "AxB CyD EzF")
    check("one internal edge", "xyz", "RzPQyS yxA")
    check("path with one middle contact", "xyz", "AxB CzD xyE zy")
    check("path with single contacts, distinct", "xyz", "AxyA BzyB")
    check("path with single contacts, equal", "xyz", "AxyA AzyA")
    check("path with single first contact", "xyz", "BzC zyxAyD")
    check("path with first and middle single", "xyz", "zyxAy ABzC")
    check("transitive triangle", "xyz", "QxyzPQ xz")

