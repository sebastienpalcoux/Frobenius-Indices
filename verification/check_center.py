#!/usr/bin/env python3
"""Exact checks for the forgetful matrix of the rank-six center.

Run with Python 3.9 or later and assertions enabled. No input files or
external packages are required. The first part verifies the calculations
in the orbit argument. The second gives an independent finite enumeration
using the Gram equation, products in the based ring and disjoint supports.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import isqrt

I = range(6)
SMALL = (1, 2, 5)
E = tuple(tuple(int(i == j) for j in I) for i in I)
UNIT = E[0]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k*x for x in a)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def total(vectors):
    return tuple(map(sum, zip(*vectors)))


def linear(weights, vectors):
    return total(scale(c, v) for c, v in zip(weights, vectors))


# A symmetric triple ijk records [X_i X_j : X_k].
triples = {s: 1 for s in (
    "112 113 124 133 134 144 145 155 223 225 "
    "233 234 244 245 333 334 335 345 355 445").split()}
triples.update({"344": 2, "444": 2})


def multiplicity(i, j, k):
    a, b, c = sorted((i, j, k))
    return int(b == c) if a == 0 else triples.get(f"{a}{b}{c}", 0)


N = tuple(tuple(tuple(multiplicity(i, j, k) for k in I)
                for j in I) for i in I)
P = ((1, 0, 0,  0,  0, 0),
     (1, 0, 1, -1,  0, 0),
     (1, 0, 0, -1,  0, 1),
     (1, 1, 1, -1, -1, 1),
     (1, 1, 1, -2,  0, 1),
     (1, 1, 0, -1,  0, 0))


def transform(v):
    return tuple(dot(row, v) for row in P)


def multiply(a, b):
    return linear(a, (linear(b, row) for row in N))


def orbit(v):
    """Choose a single overall sign per column. Reject mixed signs."""
    out = set()
    for _ in range(3):
        if max(v) <= 0:
            v = scale(-1, v)
        if min(v) < 0:
            return ()
        out.add(v)
        v = transform(v)
    return tuple(sorted(out))


# Arithmetic in Z[t], t^3 = 3t+1. Coordinates refer to 1, t, t^2.
def fieldmul(r, s):
    a, b, c = r
    x, y, z = s
    h, k = b*z+c*y, c*z
    return (a*x+h, a*y+b*x+3*h+k, a*z+b*y+c*x+3*k)


def sigma(r):
    a, b, c = r
    return (a-2*b+2*c, -b-c, b)


def norm(r):
    n, p, q = fieldmul(r, fieldmul(sigma(r), sigma(sigma(r))))
    assert p == q == 0
    return n


one, u = (1, 0, 0), (1, 1, 0)
FP = (one, u, u, (-1, 1, 1), (0, 1, 1), u)
CHI = (one, (0, -1, 0), (-2, 0, 1), one, (-1, 0, 0), (2, 1, -1))
SQUARES = tuple(N[i][i] for i in I)
PRODUCTS = tuple(sorted(N[i][j] for i, j in product(I, repeat=2)))
G = tuple(tuple(sum(dot(A[i], A[j]) for A in N) for j in I) for i in I)


def check_action():
    for i, j, k, l in product(I, repeat=4):
        assert dot(N[i][j], N[k][l]) == dot(N[i][k], N[j][l])
    for v in E:
        assert transform(transform(transform(v))) == v
    characters = set()
    for start in (FP, CHI):
        row = start
        for _ in range(3):
            characters.add(row)
            f = total(fieldmul(x, x) for x in row)
            assert norm(f) == 3**6
            if start == CHI:
                assert f == scale(9, one)
            for i, j in product(I, repeat=2):
                assert linear(N[i][j], row) == fieldmul(row[i], row[j])
            for j in I:
                # row P / f = sigma(row) / sigma(f)
                assert fieldmul(linear(transform(E[j]), row), sigma(f)) == (
                    fieldmul(sigma(row[j]), f))
            row = tuple(map(sigma, row))
        assert row == start
    assert len(characters) == 6
    assert G[0] == (6, 3, 3, 6, 3, 3)
    O = orbit(UNIT)
    assert len(O) == 3 and set(O) <= set(SQUARES)
    assert sub(G[0], total(O)) == (3, 1, 1, 3, 0, 1)
    assert set(SQUARES)-set(O) == {total((UNIT, E[i], E[3])) for i in SMALL}
    order = SMALL + (3, 4)
    H = tuple(tuple(G[i][j]-sum(v[i]*v[j] for v in SQUARES)
                    for j in order) for i in order)
    assert H == ((12, 4, 4, 8, 12), (4, 12, 4, 8, 12),
                 (4, 4, 12, 8, 12), (8, 8, 8, 16, 16),
                 (12, 12, 12, 16, 28))
    for i in SMALL:
        for j in SMALL:
            if i != j:
                assert N[i][j][4] == 1 and sum(N[i][j]) == 2
                assert N[i][i] != N[j][j]
    print("Character action, unit columns and residual Gram matrix verified.")


def rotate(w):
    return w[1:] + w[:1]


def check_orbit_bounds():
    """All signed triples with D>0, L>0, L<=8, up to a cyclic shift."""
    cases = {}
    for b, d in product(range(3), (1, 2)):
        L = b*b + b*d + d*d
        if L > 8:
            continue
        for w in product(range(d+1), repeat=3):
            D = dot(w, w) - dot(w, rotate(w))
            if not D or w != max(w, rotate(w), rotate(rotate(w))):
                continue
            k = b-d + sum(w)
            z = (0, w[0], w[1], d, d+k, w[2])
            cols = (transform(transform(z)), z, transform(z))
            assert [v[3] for v in cols] == [b, d, -b-d]
            assert all(v[4]-v[3] == k for v in cols)
            A = tuple(sum(v[3]*v[i] for v in cols)-L for i in SMALL)
            assert dot(A, A) == 2*L*D and max(map(abs, A)) <= L
            if dot(A, A) > 3*(8-L)**2 or not orbit(z):
                continue
            assert L in (1, 3, 4)
            gain = D - k*k
            if gain > 0:
                assert b == 0
                norms = (norm(linear(z, FP)), norm(linear(z, CHI)))
                cases[d, w] = (gain, A, norms)
                if d == 1:
                    assert cols[0] in [E[i] for i in SMALL]
    assert cases == {
        (1, (1, 0, 0)): (1, (1, 0, -1), (-1, -1)),
        (2, (2, 0, 0)): (4, (4, 0, -4), (-8, -8)),
        (2, (1, 1, 0)): (1, (0, 2, -2), (-8, 1)),
        (2, (2, 1, 0)): (2, (2, 2, -4), (-19, 17)),
        (2, (2, 0, 1)): (2, (4, -2, -2), (-19, -1))}
    print("Positive orbit contributions and cubic norms verified.")


# Independent enumeration. Store a symmetric matrix by its upper triangle.
IJ = tuple(combinations_with_replacement(I, 2))
DIAG = tuple(IJ.index((i, i)) for i in I)


def gram(columns):
    return tuple(sum(v[i]*v[j] for v in columns) for i, j in IJ)


def first_nonzero(v):
    return next(i for i, x in enumerate(v) if x)


def enumerate_profiles():
    forced = orbit(UNIT)
    target = tuple(G[i][j] for i, j in IJ)
    assert gram(PRODUCTS) == target
    residual = sub(target, gram(forced))
    box = [range(isqrt(residual[i])+1) for i in DIAG]
    candidates = {orbit(v) for v in product(*box) if any(v)}
    orbits = [o for o in candidates if o and min(sub(residual, gram(o))) >= 0]
    orbits.sort(key=lambda o: (first_nonzero(gram(o)), o))
    assert len(orbits) == 39
    matrices = tuple(map(gram, orbits))

    @lru_cache(None)
    def search(k, r):
        if not any(r):
            return ((),)
        if k == len(matrices) or first_nonzero(r) < first_nonzero(matrices[k]):
            return ()
        # All 2-by-2 principal minors of a Gram remainder are nonnegative.
        if any(c*c > r[DIAG[i]]*r[DIAG[j]] for (i, j), c in zip(IJ, r)):
            return ()
        A = matrices[k]
        top = min(x//y for x, y in zip(r, A) if y)
        return tuple(m*orbits[k]+tail for m in range(top+1)
                     for tail in search(k+1, sub(r, scale(m, A))))

    profiles = [tuple(sorted(forced+tail)) for tail in search(0, residual)]
    assert len(set(profiles)) == len(profiles) == 64
    assert all(gram(B) == target for B in profiles)
    assert all(sorted(v for v in B if v[0]) == sorted(SQUARES)
               for B in profiles)
    return profiles


def tests(B):
    """Return the number of successive necessary conditions passed."""
    mult = Counter(B)
    gens = sorted(set(mult)-{UNIT}, key=lambda v: (-v[0], -sum(v), v))
    mandatory = tuple(i for i in I if E[i] not in gens)

    @lru_cache(None)
    def in_monoid(r):
        if not any(r):
            return True
        # Use one generator meeting an occupied coordinate. No upper
        # bound on multiplicities is needed, since each step reduces r.
        if all(r[i] == 0 for i in mandatory):
            return True  # Only singleton generators are needed.
        i = min((i for i in mandatory if r[i]), key=lambda i: (i != 0, r[i]))
        for v in gens:
            if v[i]:
                rest = sub(r, v)
                if min(rest) >= 0 and in_monoid(rest):
                    return True
        return False

    vs = sorted(mult, key=sum)
    small = [v for v in vs if not v[0] and dot(v, v) <= 4]
    if any(not in_monoid(sub(multiply(v, v), UNIT)) for v in small):
        return 0
    if any(not in_monoid(sub(multiply(v, v), UNIT)) for v in vs):
        return 1
    for v, w in combinations_with_replacement(vs, 2):
        if v != w or mult[v] >= 2:
            if not in_monoid(multiply(v, w)):
                return 2
    for i, j in combinations(SMALL, 2):
        need = mult[E[i]]*mult[E[j]]
        available = sum(1 for v in B if v[4] and min(sub(N[i][j], v)) >= 0)
        if available < need:
            return 3
    return 4


def cross_check():
    profiles = enumerate_profiles()
    result = [(tests(B), B) for B in profiles]
    counts = [sum(stage >= i for stage, B in result) for i in range(5)]
    assert counts == [64, 22, 22, 7, 1]
    assert all(any(B.count(E[i]) >= 2 for i in SMALL)
               for stage, B in result if stage >= 1)
    assert [B for stage, B in result if stage == 4] == [PRODUCTS]
    print("Additional admissible orbits: 39.")
    for label, count in zip(("Gram equation", "Small squares", "All squares",
                             "Mixed products", "Disjoint supports"), counts):
        print(f"{label}: {count}")
    print("The unique multiset consists of the 36 ordered products.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled (without -O).")
    check_action()
    check_orbit_bounds()
    cross_check()
