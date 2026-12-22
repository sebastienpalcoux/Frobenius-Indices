#!/usr/bin/env python3
"""Check the module ranks and connected indices of Deligne powers.

Run with Python 3.9 or later: python3 verify_two_counts.py
The standard library suffices. No data files or floating point operations.
The two constructions and the index-set formula in Corollary 10.4 are
the categorical input. This script checks their numerical consequences.
"""
from collections import Counter
from itertools import permutations
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O so that all assertions are enabled.")

# In Z[a], encode u+v*a+w*a^2 as (u,v,w), with a^3=3a+1.
ONE, A, A2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def mul(x, y):
    raw = [0] * 5
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            raw[i+j] += u*v
    for i in (4, 3):
        raw[i-3] += raw[i]
        raw[i-2] += 3*raw[i]
    return tuple(raw[:3])


def norm(x):
    # Determinant of multiplication by x in the integral power basis.
    u, v, w = (mul(x, b) for b in (ONE, A, A2))
    return (u[0]*(v[1]*w[2]-v[2]*w[1])
            - u[1]*(v[0]*w[2]-v[2]*w[0])
            + u[2]*(v[0]*w[1]-v[1]*w[0]))


def powers(x, n):
    result = [ONE]
    for _ in range(n):
        result.append(mul(result[-1], x))
    return result


def multiply_sets(left, right):
    return {mul(x, y) for x in left for y in right}


def cycle_count(p):
    seen = set()
    k = 0
    for i in range(len(p)):
        if i not in seen:
            k += 1
            while i not in seen:
                seen.add(i)
                i = p[i]
    return k


def check(limit=20):
    def cubic(x):
        return x**3 - 3*x - 1

    # No rational root. Three distinct sign changes isolate all roots.
    assert [cubic(x) for x in (-2, -1, 0, 1, 2)] == [-3, 1, -1, -3, 1]
    u, v, w = (1, 1, 0), (-1, 1, 1), (0, 1, 1)
    U, V, W = [mul(x, x) for x in (u, v, w)]
    h = tuple(9*x for x in U)
    T = {ONE, U, V, W}
    assert mul(A, v) == U and mul(A2, U) == W
    assert mul(V, W) == mul(U, mul(U, U))
    assert list(map(norm, (A, u, U, V, W, h))) == [1, -1, 1, 1, 1, 729]
    up, vp, wp, hp = [powers(x, limit) for x in (U, V, W, h)]

    ranks = Counter({6: 1})
    tsets = [{ONE}]
    all_indices = T.copy()
    print(" n    module classes       distinct indices")
    for n in range(1, limit + 1):
        # Branch on actual ranks. Compare with permutations by cycle count.
        counts = Counter({k: ranks[6**k] for k in range(1, n+1)})
        assert sum(counts.values()) == sum(ranks.values()) == factorial(n)
        assert sum(rank*number for rank, number in ranks.items()) == factorial(n+5)//factorial(5)
        if n <= 8:
            assert counts == Counter(cycle_count(p) for p in permutations(range(n)))
        # Equality at n+1 integers determines a polynomial of degree at most n.
        for x in range(n+1):
            assert sum(c*x**k for k, c in counts.items()) == prod(x+j for j in range(n))

        # Build T^n directly, with no use of the normal-form reduction.
        tsets.append(multiply_sets(tsets[-1], T))
        normal = [mul(up[i], mul(vp[j], wp[l]))
                  for i in range(min(2, n)+1)
                  for j in range(n-i+1)
                  for l in range(n-i-j+1)]
        assert set(normal) == tsets[n]
        assert len(normal) == len(tsets[n]) == 1 + 3*n*(n+1)//2

        # Compare the direct set T(T union {h})^(n-1) with all rank layers.
        layers = set()
        for k in range(1, n+1):
            layer = {mul(hp[n-k], y) for y in tsets[k]}
            assert len(layer) == len(tsets[k]) and layers.isdisjoint(layer)
            assert all(norm(y) == 729**(n-k) for y in layer)
            layers.update(layer)
        assert all_indices == layers
        assert len(all_indices) == n + n*(n+1)*(n+2)//2
        print(f"{n:2d} {sum(counts.values()):20d} {len(all_indices):12d}")
        if n == 3:
            assert ranks == {6: 2, 36: 3, 216: 1}
            print("     n=3 ranks with multiplicities:", dict(sorted(ranks.items())))
            print("     n=3 layer sizes:", [len(s) for s in tsets[1:]])

        if n < limit:
            nxt = Counter()
            for rank, number in ranks.items():
                nxt[6*rank] += number     # One external product per class.
                nxt[rank] += n*number    # n extensions on the same category.
            ranks = nxt
            all_indices = multiply_sets(all_indices, T | {h})
    print(f"All checks passed for n = 1,...,{limit}.")


if __name__ == "__main__":
    check()
