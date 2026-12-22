"""Check the finite witnesses in certificate.json without importing the search programs.

The root data certify the relative order and location of the candidate roots.
The tree data certify the two Gram polynomials and the specified eigenvectors.
Exhaustiveness is a separate argument in the paper and the enumeration programs.
"""
import json
from fractions import Fraction
from pathlib import Path


def value(poly, x):
    y = 0
    for c in reversed(poly):
        y = y*x+c
    return y


def multiply(p, q):
    result = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return result


def check_candidates(records):
    names = 'q7 H13 EH q8 q9 H17 q10 alpha q11 q12 q13 H21 q14'.split()
    assert [x['name'] for x in records] == names
    last = 4
    for x in records:
        p = x['polynomial']
        assert p[-1] == 1 and len(x['intervals']) == len(p)-1
        right = 0
        above = 0
        for ends in x['intervals']:
            left, upper = map(Fraction, ends)
            assert right < left < upper
            assert value(p, left)*value(p, upper) < 0
            assert upper < 4 or left > 4
            above += left > 4
            right = upper
        assert above == (2 if x['name'] == 'q13' else 1)
        assert last < left
        last = right
    assert last < Fraction(4801938, 10**6)
    print('Certified root intervals and order for all 13 candidate polynomials.')


def gram(columns, n):
    # Odd vertices are distinct even when their neighborhoods coincide.
    assert len(columns) == 7
    assert all(len(set(c)) == len(c) > 0 for c in columns)
    assert set().union(*columns) == set(range(n))
    assert sum(map(len, columns)) == n+len(columns)-1
    reached = {0}
    for _ in range(n):
        for col in columns:
            if reached.intersection(col):
                reached.update(col)
    assert len(reached) == n
    return [[sum(i in col and j in col for col in columns)
             for j in range(n)] for i in range(n)]


def charpoly(A):
    # Newton's identities applied to the traces of A^k.
    n = len(A)
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    c, traces = [1], [n]
    for k in range(1, n+1):
        B = [[sum(a*b for a, b in zip(row, col)) for col in zip(*B)] for row in A]
        traces.append(sum(B[i][i] for i in range(n)))
        t = -sum(c[k-j]*traces[j] for j in range(1, k+1))
        assert t % k == 0
        c.append(t//k)
    return c[::-1]


def check_trees(records):
    assert [r['even_vertex_count'] for r in records] == [11, 9]
    for r in records:
        n = r['even_vertex_count']
        A = gram(r['odd_neighborhoods'], n)
        p = [-5, 12, -7, 1]
        roots = [0]*4+[1, 2, 3, 4] if n == 11 else [0]*3+[1, 3, 4]
        for t in roots:
            p = multiply(p, [-t, 1])
        assert charpoly(A) == r['gram_characteristic_polynomial'] == p
        vectors = r['eigenvectors']
        assert set(vectors) == ({'2'} if n == 11 else {'1', '3', '4'})
        for key, v in vectors.items():
            assert len(v) == n and any(v) and 0 in v
            assert [sum(x*y for x, y in zip(row, v)) for row in A] == [int(key)*x for x in v]
            assert v[0] == (0 if n == 11 else 1)
        if n == 9:
            assert sum(x*x for x in vectors['1']) == 6
        print('Certified the tree, Gram polynomial and specified eigenvectors for Gamma_'+str(n)+'.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    data = json.loads(Path(__file__).with_name('certificate.json').read_text(encoding='utf-8'))
    check_candidates(data['candidates'])
    check_trees(data['trees'])
