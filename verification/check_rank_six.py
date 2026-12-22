#!/usr/bin/env python3
"""Connected indices for Schopieray's non-pseudounitary rank-six ring.

Source: A. Schopieray, Non-pseudounitary fusion, arXiv:2010.02958,
Example 1, equations (1) and (2), with basis in order X_0,...,X_5.
Run with Python 3.8+ and no extra packages. All arithmetic is exact.

This script checks the signed structure-constant argument and the character,
trace, projection, and trigonometric identities in the proof. All of the
calculations can also be done by hand.
"""

from fractions import Fraction
from itertools import combinations_with_replacement, product

# Each string records one fusion matrix N_i, with (N_i)_{jk} = N_{ij}^k.
ROWS = (
    '100000 010000 001000 000100 000010 000001',
    '010000 101100 010010 010110 001111 000011',
    '001000 010010 100101 001110 010111 001010',
    '000100 010110 001110 111111 011121 000111',
    '000010 001111 010111 011121 111221 011110',
    '000001 000011 001010 000111 011110 110100',
)
N = [[tuple(map(int, row)) for row in m.split()] for m in ROWS]
I = range(6)

# Triples in Z[a], a = 2 cos(pi/9), a^3 = 3a + 1.
ZERO, ONE, TWO = (0, 0, 0), (1, 0, 0), (2, 0, 0)
A, A2 = (0, 1, 0), (0, 0, 1)
U, B, C = (1, 1, 0), (-1, 1, 1), (0, 1, 1)
DIMS = (ONE, U, U, B, C, U)
FLOORS = (1, 2, 2, 4, 5, 2)


def add(x, y):
    return tuple(u + v for u, v in zip(x, y))


def scale(k, x):
    return tuple(k * v for v in x)


def mul(x, y):
    a, b, c = x
    d, e, f = y
    t3, t4 = b*f + c*e, c*f
    return a*d + t3, a*e + b*d + 3*t3 + t4, a*f + b*e + c*d + 3*t4


def sgn(x):
    # The largest real root lies in (1879/1000, 1880/1000).
    # Refine by bisection until interval evaluation settles the sign.
    if x == ZERO:
        return 0
    lo, hi = Fraction(1879, 1000), Fraction(1880, 1000)
    assert lo**3 - 3*lo - 1 < 0 < hi**3 - 3*hi - 1
    while True:
        u, v, w = x
        if u + min(v*lo, v*hi) + min(w*lo*lo, w*hi*hi) > 0:
            return 1
        if u + max(v*lo, v*hi) + max(w*lo*lo, w*hi*hi) < 0:
            return -1
        mid = (lo + hi)/2
        if mid**3 - 3*mid - 1 < 0:
            lo = mid
        else:
            hi = mid


def dim(m):
    return tuple(sum(m[i] * DIMS[i][j] for i in I) for j in range(3))


def check_input():
    for i, j, k in product(I, repeat=3):
        assert N[i][j][k] == N[i][k][j] == N[k][i][j]
        assert N[i][j][0] == int(i == j)
    for i, j in product(I, repeat=2):
        assert dim(N[i][j]) == mul(DIMS[i], DIMS[j])
        for k, l in product(I, repeat=2):
            assert sum(N[i][j][s] * N[s][k][l] for s in I) == sum(
                N[j][k][s] * N[i][s][l] for s in I)
    for x, n in zip(DIMS, FLOORS):
        assert sgn(add(x, scale(-n, ONE))) >= 0
        assert sgn(add(x, scale(-n-1, ONE))) < 0


def qint_sq(j, n):
    # [j]_n^2 = (sin(j*pi/n)/sin(pi/n))^2, using the cosine recurrence.
    x = {9: add(A2, scale(-1, TWO)), 18: A}[n]
    p, q = ZERO, ONE
    for _ in range(1, j):
        p, q = q, add(TWO, add(mul(x, q), scale(-1, p)))
    return q


def trace_test():
    # X_1, X_2 and X_5 have the three roots of t^3 - 3*t + 1 as values.
    chi = (ONE, (0, -1, 0), (-2, 0, 1), ONE, (-1, 0, 0), (2, 1, -1))
    for i, j in product(I, repeat=2):
        expected = ZERO
        for b in I:
            expected = add(expected, scale(N[i][j][b], chi[b]))
        assert expected == mul(chi[i], chi[j])
    # The field traces of 1,a,a^2 are 3,0,6.
    def trace_vector(char):
        return tuple(3*p + 6*r for p, _, r in char)
    fp, other = trace_vector(DIMS), trace_vector(chi)
    assert fp == (3, 3, 3, 3, 6, 3)
    assert other == (3, 0, 0, 3, -3, 0)
    assert tuple(sum(N[i][j][j] for j in I) for i in I) == tuple(
        x + y for x, y in zip(fp, other))

    p, _, r = mul(U, U)
    assert 3*p + 6*r == 9
    assert add(ONE, add(B, scale(-1, C))) == ZERO
    assert add(ONE, add(chi[3], scale(-1, chi[4]))) == scale(3, ONE)
    assert N[4][4] == (1, 1, 1, 2, 2, 1)
    assert add(ONE, add(U, B)) == mul(U, U)
    total = ZERO
    for d in DIMS:
        total = add(total, mul(d, d))
    assert total == scale(9, mul(U, U))
    assert sgn(add(scale(2, add(ONE, C)), scale(-9, ONE))) > 0
    for d, j in zip((ONE, U, B, C), (1, 3, 5, 7)):
        assert mul(d, d) == qint_sq(j, 18)
    print("Character, trace, projection, and sine identities verified.")


def signed_test():
    # A sorted string represents an unordered index triple.
    def key(i, j, k):
        return "".join(map(str, sorted((i, j, k))))

    table = {key(i, j, k): N[i][j][k]
             for i, j, k in combinations_with_replacement(I, 3)}
    for n, entries in [(1, "112 113 124 133 134 144 145 155 223 225 "
                            "233 234 244 245 333 334 335 345 355 445"),
                       (2, "344 444")]:
        assert sorted(t for t in table if table[t] == n and "0" not in t
                      ) == entries.split()
    known = {t: n for t, n in table.items() if n == 0 or "0" in t}
    for k, support in [(1, [3, 4, 5]), (2, [1, 3, 4]),
                       (3, [1, 2, 3, 4, 5]), (5, [2, 3, 4])]:
        assert support == [i for i in I if N[i][i][k]]
        # On common supports, multiplicity-free pairs force saturation
        # and agreement of signs. Check connectivity of those pairs.
        reachable = {support[0]}
        while True:
            new = {j for i in reachable for j in support if max(N[i][j]) == 1}
            if new <= reachable:
                break
            reachable.update(new)
        assert reachable == set(support)
        for i in support:
            known[key(i, i, k)] = N[i][i][k]
    assert table["124"] == 1
    known["124"] = 1

    def pairing(word):
        i, j, k, l = map(int, word)
        return [(key(i, j, t), key(k, l, t)) for t in I
                if N[i][j][t] and N[k][l][t]]

    equations = [
        ("1123", "1213", "134"), ("1124", "1214", "234"),
        ("1125", "1215", "145"), ("1134", "1314", "334"),
        ("1225", "1522", "245"), ("1145", "1415", "345"),
        ("1244", "1424", "444"),
    ]
    for lhs, rhs, var in equations:
        assert sorted(lhs) == sorted(rhs)
        left, right = pairing(lhs), pairing(rhs)
        assert {t for term in left + right for t in term} - set(known) == {var}
        n = table[var]
        possible = []
        for value in range(-n, n + 1, 2):
            coeff = dict(known, **{var: value})
            x = sum(coeff[p] * coeff[q] for p, q in left)
            y = sum(coeff[p] * coeff[q] for p, q in right)
            if x == y:
                possible.append(value)
        assert possible == [n]
        known[var] = n
    assert known == table
    print("All seven associativity equations force the stated signs.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    check_input()
    signed_test()
    trace_test()
