#!/usr/bin/env python3
"""Exact coefficient test for 17 <= p <= 37. Run without -O."""

from collections import Counter
from itertools import combinations

from small_primes import name, patterns, value, sizes, vertices, rows, distances, excludes


def simple(table):
    """Try weights one on all distances or on at most three distances."""
    indices = range(len(table[0])-1)
    if excludes(table, [(i, 1) for i in indices]):
        return True
    for k in range(1, 4):
        for subset in combinations(indices, k):
            if excludes(table, [(i, 1) for i in subset]):
                return True
    return False


def check(p):
    scalar = higher = 0
    last = []
    for seq in patterns(p):
        mult = Counter(value(seq, i, p) for i in range(p))
        if p - max(mult.values()) < 4:
            continue
        points = vertices(seq)
        if sizes(seq) == (1, 0):
            scalar += 1
            assert all(x*x < 2*y*y for x, y in points)
            for sign in (-1, 1):
                assert any(sign*a+b > 0 for a,b in rows(seq)), (seq, sign)
            continue
        higher += 1
        table = [distances(seq, v) for v in points]
        if not simple(table):
            last.append(name(seq))
            assert seq[:-2] == (1,)*(p//2-2)
            # Distances 0, i, j refer to 01, 1V, 1W in that order.
            i, j = {(2, 3): (3, 4), (2, 21): (4, 5),
                    (21, 2): (5, 4), (21, 22): (5, 7)}[seq[-2:]]
            assert excludes(table, [(0, 1), (i, 4), (j, 3)])
    print(p, scalar, higher, last)
    return scalar, higher, len(last)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    expected = {17:(22, 62, 4), 19:(18, 68, 4), 23:(10, 70, 1),
                29:(14, 47, 0), 31:(14, 49, 0), 37:(18, 52, 0)}
    for p, counts in expected.items():
        assert check(p) == counts
