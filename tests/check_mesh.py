#!/usr/bin/env python3
"""Checks a CARP text mesh: no flat tetrahedra, closed surface, expected size.

usage: check_mesh.py MESH(no extension) --tets N [--surfaces S]
The number of tetrahedra can differ from N by 3 %. Only the standard library
is used.
"""
import argparse
import sys
from collections import Counter


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mesh")
    parser.add_argument("--tets", type=int, required=True)
    parser.add_argument("--surfaces", type=int, default=None)  # not checked if omitted
    args = parser.parse_args()

    with open(args.mesh + ".pts") as f:
        nb_points = int(f.readline())
        points = [tuple(map(float, line.split())) for line in f]
    with open(args.mesh + ".elem") as f:
        nb_tets = int(f.readline())
        tets = [tuple(map(int, line.split()[1:5])) for line in f]

    errors = []
    if len(points) != nb_points or len(tets) != nb_tets:
        errors.append("the files are not complete")
    if abs(nb_tets - args.tets) > 0.03 * args.tets:
        errors.append(f"{nb_tets} tetrahedra, about {args.tets} expected")

    flat = 0
    faces = Counter()
    for a, b, c, d in tets:
        pa = points[a]
        u, v, w = ([q - p for p, q in zip(pa, points[i])] for i in (b, c, d))
        det = (u[0] * (v[1] * w[2] - v[2] * w[1])
               - u[1] * (v[0] * w[2] - v[2] * w[0])
               + u[2] * (v[0] * w[1] - v[1] * w[0]))
        longest = max(sum(x * x for x in e) for e in (u, v, w)) ** 1.5
        flat += abs(det) <= 1e-6 * longest
        for face in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            faces[tuple(sorted(face))] += 1
    if flat:
        errors.append(f"{flat} flat tetrahedra")

    # surface: faces of one tetrahedron; closed if each edge has two of them
    boundary = [face for face, n in faces.items() if n == 1]
    edges = Counter()
    parent = {}

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b, c in boundary:
        for i in (a, b, c):
            parent.setdefault(i, i)
        for i, j in ((a, b), (a, c), (b, c)):
            edges[(i, j)] += 1
            parent[find(i)] = find(j)
    open_edges = sum(n != 2 for n in edges.values())
    if open_edges:
        errors.append(f"{open_edges} edges where the surface is not closed")
    surfaces = len({find(i) for i in parent})
    if args.surfaces is not None and surfaces != args.surfaces:
        errors.append(f"{surfaces} separate surfaces, {args.surfaces} expected")

    print(f"{args.mesh}: {nb_points} points, {nb_tets} tetrahedra, "
          f"{surfaces} closed surfaces" if not errors else
          f"{args.mesh}: ERROR: " + "; ".join(errors))
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
