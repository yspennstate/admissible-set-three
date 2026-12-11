"""Exact check of the admissible set of the lifted polytope P_d, for a given d.

P_d = {(x, t) in R^d x R : x_i >= 0, sum x_i = 3, x_i + x_j <= 2 (i < j), 0 <= t <= x_4 + ... + x_d}.
The base is the polytope R_{d-1} of Pineda-Villavicencio (arXiv:2612.14887), in its x-coordinates.

Method. Vertices are found by solving every square system of the inequalities in exact rational arithmetic, and
faces are the nonempty intersections of the vertex sets of the facet inequalities. For each face F of dimension
k >= 2 the script computes the dimension of the space of facet support numbers that are compatible at every
vertex of F (one displacement of the vertex realises the change of all incident facets), minus k for the
translations. This is the dimension of the type cone of F modulo translations; it equals 1 exactly when F is
Minkowski indecomposable. D_d(P) is the set of k in {2, ..., d-1} for which no k-face has the value 1.

Usage: python verify_lift.py d      (d >= 5; d = 5 and d = 6 take seconds to minutes)
The script exits 0 and prints RESULT PASS when P_d is indecomposable and D_d(P_d) = {3}.
"""

import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def rref(matrix, width):
    rows = [[Fraction(x) for x in row] for row in matrix]
    pivots = []
    for col in range(width):
        r0 = len(pivots)
        p = next((i for i in range(r0, len(rows)) if rows[i][col]), None)
        if p is None:
            continue
        rows[r0], rows[p] = rows[p], rows[r0]
        piv = rows[r0][col]
        rows[r0] = [x / piv for x in rows[r0]]
        for i, row in enumerate(rows):
            if i != r0 and row[col]:
                f = row[col]
                rows[i] = [x - f * y for x, y in zip(row, rows[r0])]
        pivots.append(col)
    return rows[:len(pivots)], pivots


def solve_square(matrix, rhs):
    n = len(matrix)
    rows, pivots = rref([(*row, b) for row, b in zip(matrix, rhs)], n + 1)
    if pivots != list(range(n)):
        return None
    return tuple(row[-1] for row in rows)


def tangent_basis(points):
    o = points[0]
    return rref([[x - y for x, y in zip(p, o)] for p in points[1:]], len(o))[0]


class Polytope:
    def __init__(self, ineqs):
        self.ineqs = ineqs
        n = len(ineqs[0][0])
        pts = set()
        for sub in combinations(ineqs, n):
            A, b = zip(*sub)
            p = solve_square(A, b)
            if p is not None and all(dot(a, p) <= c for a, c in ineqs):
                pts.add(p)
        self.vertices = tuple(sorted(pts))
        self.whole = frozenset(range(len(self.vertices)))
        self.active = [frozenset(i for i, p in enumerate(self.vertices) if dot(a, p) == c) for a, c in ineqs]
        faces = {self.whole}
        for act in self.active:
            faces.update([f & act for f in faces if f & act])
        self.tangent = {f: tangent_basis([self.vertices[i] for i in sorted(f)]) for f in faces}
        assert len(self.tangent[self.whole]) == n

    def faces(self, k):
        return [f for f, t in self.tangent.items() if len(t) == k]

    def type_cone_dim(self, face):
        tan = self.tangent[face]
        k = len(tan)
        facets = {}
        for (a, _), act in zip(self.ineqs, self.active):
            sub = act & face
            if sub and len(self.tangent[sub]) == k - 1:
                facets.setdefault(sub, tuple(dot(a, v) for v in tan))
        vsets, normals = list(facets), list(facets.values())
        rel = []
        for v in face:
            inc = [i for i, vs in enumerate(vsets) if v in vs]
            _, piv = rref(list(zip(*(normals[i] for i in inc))), len(inc))
            assert len(piv) == k
            basis = [inc[j] for j in piv]
            bt = list(zip(*(normals[i] for i in basis)))
            for i in inc:
                if i in basis:
                    continue
                co = solve_square(bt, normals[i])
                r = [Fraction(0)] * len(facets)
                r[i] = Fraction(1)
                for bi, c in zip(basis, co):
                    r[bi] = -c
                rel.append(r)
        rank = len(rref(rel, len(facets))[1]) if rel else 0
        out = len(facets) - rank - k
        assert out >= 1
        return out


def base_rows(d):
    # R_{d-1} in R^d with x_d = 3 - (x_1 + ... + x_{d-1}) eliminated; coordinates x_1..x_{d-1}.
    m = d - 1
    coords = [tuple(int(i == j) for j in range(m)) for i in range(m)] + [(-1,) * m]
    const = [0] * m + [3]
    rows = [(tuple(-e for e in a), c) for a, c in zip(coords, const)]
    for i, j in combinations(range(d), 2):
        rows.append((tuple(x + y for x, y in zip(coords[i], coords[j])), 2 - const[i] - const[j]))
    return tuple(rows)


def main():
    d = int(sys.argv[1])
    assert d >= 5
    m = d - 1
    base = base_rows(d)
    # h = x_4 + ... + x_d = 3 - x_1 - x_2 - x_3 after the elimination; rows t >= 0 and t <= h.
    lift_rows = tuple(((*a, 0), c) for a, c in base)
    lift_rows += (((0,) * m + (-1,), 0), ((1, 1, 1) + (0,) * (m - 3) + (1,), 3))
    Q = Polytope(base)
    P = Polytope(lift_rows)
    zeros = [p for p in Q.vertices if sum(p[:3]) == 3]
    print("d = %d; base R_%d: f-vector %s" % (d, m, tuple(len(Q.faces(k)) for k in range(m))))
    print("zeros of h on the base: %s" % (zeros,))
    print("P_%d: f-vector %s" % (d, tuple(len(P.faces(k)) for k in range(d))))
    ok = zeros == [(1, 1, 1) + (0,) * (m - 3)]
    # the base facts used from Pineda-Villavicencio, checked here directly for this d
    base_whole = Q.type_cone_dim(Q.whole)
    quads = all(len(f) == 4 for f in Q.faces(2))
    base3 = Counter(Q.type_cone_dim(f) for f in Q.faces(3))
    print("base R_%d: type cone dimension %d (indecomposable iff 1); every 2-face has 4 vertices: %s; "
          "3-faces type cone dimensions %s" % (m, base_whole, quads, sorted(base3.items())))
    ok &= base_whole == 1 and quads and base3.get(1, 0) == 0
    D = []
    for k in range(2, d + 1):
        spec = Counter(P.type_cone_dim(f) for f in P.faces(k))
        print("P_%d, %d-faces: type cone dimension modulo translations -> count %s" % (d, k, sorted(spec.items())))
        if k == d:
            ok &= spec == Counter({1: 1})
        elif spec.get(1, 0) == 0:
            D.append(k)
    print("P_%d indecomposable: %s;  D_%d(P_%d) = %s" % (d, ok, d, d, D))
    ok &= D == [3]
    # control: the same lift with a strictly positive height (t <= h + 1) is decomposable
    ctrl_rows = lift_rows[:-1] + (((1, 1, 1) + (0,) * (m - 3) + (1,), 4),)
    C = Polytope(ctrl_rows)
    cdim = C.type_cone_dim(C.whole)
    print("control, height h + 1: type cone dimension %d (decomposable expected, value > 1)" % cdim)
    ok &= cdim > 1
    print("RESULT", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
