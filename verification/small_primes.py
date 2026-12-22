#!/usr/bin/env python3
"""Certify the small prime step for real cyclotomic integers.
Python 3.10+ standard library. All bounds are rational.
Run without -O so assertions are active.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
from math import gcd, factorial

SCALE = 10**9


def atan(q):
    """First 20 terms of atan(1/q), with an alternating-series enclosure."""
    a = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(20))
    return a, a+F(1, 41*q**41)


def pi_bound():
    a, b = atan(5)
    c, d = atan(239)
    v = F(3141592653589793, 10**15)
    assert v < 16*a-4*d < 16*b-4*c < v+F(1, 10**15)
    return v


PI = pi_bound()


@cache
def trig(p, j):
    """Integers within one unit of 2*SCALE*(cos, sin)(2*pi*j/p)."""
    if 2*j > p:
        x, y = trig(p, p-j)
        return x, -y
    t = PI*(2*j)/p
    assert 0 <= t < 4
    # Error in 2*(sin,cos) includes twice the error in pi.
    assert 2*SCALE*(F(4**41, factorial(41))+F(1, 10**15)) < F(1, 2)
    a = [(-1)**(i//2)*t**i/factorial(i) for i in range(41)]
    return round(2*SCALE*sum(a[::2])), round(2*SCALE*sum(a[1::2]))


def canonical(seq):
    labels = {0: 0}
    out = []
    real = comp = 0
    for i in seq:
        if i not in labels:
            if abs(i) < 20:
                real += 1
                labels[i] = real
            else:
                comp += 1
                labels[i], labels[-i] = 20+comp, -20-comp
        out.append(labels[i])
    return tuple(out)


def value(seq, i, p):
    i %= p
    if not i:
        return 0
    if i <= p//2:
        return seq[i-1]
    u = seq[p-i-1]
    return -u if abs(u) >= 20 else u


def name(seq):
    return ''.join(str(i) if abs(i) < 20 else
                   chr(ord('A' if i > 0 else 'a')+abs(i)-21) for i in seq)


def patterns(p):
    """0 is the coefficient at index zero. 1,2,... are real, A,a,... conjugate."""
    m = p//2

    def rec(seq, r, c):
        left = m-len(seq)
        if not left:
            counts = Counter(value(seq, i, p) for i in range(p))
            if p-max(counts.values()) < 2:
                return
            if (p*p-sum(u*u for u in counts.values()))*25 >= 224*(p-1):
                return
            if any(canonical(value(seq, a*i, p) for i in range(1, m+1)) < seq
                   for a in range(2, m+1)):
                return
            yield seq
            return
        # The maximum sum of squares is attained by putting all remaining
        # positions at the largest real label or largest conjugate pair.
        real = Counter({0: 1})
        pairs = Counter()
        for i in seq:
            if abs(i) < 20:
                real[i] += 2
            else:
                pairs[abs(i)] += 1
        used = sum(u*u for u in real.values())+2*sum(u*u for u in pairs.values())
        best = used+max(4*left*(max(real.values())+left),
                        2*left*(2*max(pairs.values(), default=0)+left))
        if (p*p-best)*25 >= 224*(p-1):
            return
        for i in range(r+2):
            yield from rec(seq+(i,), max(i, r), c)
        for i in range(-c, c+2):
            if i:
                label = 20+i if i > 0 else i-20
                yield from rec(seq+(label,), r, max(c, i))

    yield from rec((), 0, 0)


def sizes(seq):
    n = max((i for i in seq if 0 < i < 20), default=0)
    m = max(0, max(map(abs, seq))-20)
    return n, m


def rows(seq):
    """Linear inequalities a.x + b <= 0 as tuples (a,b), allowing input errors."""
    n, m = sizes(seq)
    p = 2*len(seq)+1
    for r in range(1, p if m else p//2+1):
        a = [0]*(n+2*m)
        for i, t in enumerate(seq, 1):
            if t:
                x, y = trig(p, i*r % p)
                if abs(t) < 20:
                    a[t-1] += x
                else:
                    j = n+2*(abs(t)-21)
                    a[j] += x
                    a[j+1] += y if t < 0 else -y
        yield tuple(a)+(-(2801938*SCALE//1000000+12*len(seq)),)
        yield tuple(-v for v in a)+(-(2*SCALE+12*len(seq)),)


def vertices(seq):
    """Rational homogeneous coordinates, last entry is positive denominator.
    Each bit of the accompanying mask denotes an active constraint.
    The list can include extra points on higher dimensional faces.
    """
    n, m = sizes(seq)
    dim = n+2*m
    points = {x+(1,): sum(1 << (2*j+(v > 0)) for j, v in enumerate(x))
              for x in product((-6, 6), repeat=dim)}
    for k, eq in enumerate(rows(seq), 2*dim):
        neg, pos, mask, out = [], [], 1 << k, {}
        for v, c in points.items():
            h = sum(a*b for a, b in zip(eq, v))
            if h < 0:
                neg.append((v, c, h))
                out[v] = c
            elif h > 0:
                pos.append((v, c, h))
            else:
                out[v] = c | mask
        for v, c, h in pos:
            for w, f, g in neg:
                common = c & f
                if common.bit_count() >= dim-1:
                    u = tuple(h*b-g*a for a, b in zip(v, w))
                    G = gcd(*u)
                    if G != 1:
                        u = tuple(a//G for a in u)
                    out[u] = out.get(u, 0) | common | mask
        points = out
    assert points
    return list(points)


def distances(seq, v):
    """Squared pair distances in order 0,1,2,...,A,a,B,b,... with common
    denominator v[-1]**2. The resulting list ends with that denominator.
    """
    n, m = sizes(seq)
    points = [(0, 0)]+[(x, 0) for x in v[:n]]
    for j in range(n, n+2*m, 2):
        points.extend([(v[j], v[j+1]), (v[j], -v[j+1])])
    return [(x-u)**2+(y-w)**2 for (x,y),(u,w) in combinations(points, 2)]+[v[-1]**2]



def labels(seq):
    """Return the labels, the unordered pairs and the label multiplicities."""
    n, m = sizes(seq)
    keys = '0'+'123456'[:n]+'AaBbCcDdEeFf'[:2*m]
    p = 2*len(seq)+1
    counts = Counter(value(seq, i, p) for i in range(p))
    codes = list(range(n+1))+[t for i in range(21, 21+m) for t in (i, -i)]
    mult = {symbol: counts[i] for symbol, i in zip(keys, codes)}
    assert len(mult) == len(counts) and sum(mult.values()) == p
    return keys, [''.join(v) for v in combinations(keys, 2)], mult


def edge(u, v, pairs):
    return u+v if u+v in pairs else v+u


def conjugate(pair, pairs):
    return edge(*pair.swapcase(), pairs)


def forced_by_mean(pairs, mult):
    """If a pair is non-torsion, its conjugate is too. Charge both."""
    p = sum(mult.values())
    mass = {k: mult[k[0]]*mult[k[1]] for k in pairs}
    total = sum(mass.values())
    forced = set()
    for k in pairs:
        extra = sum(mass[j] for j in {k, conjugate(k, pairs)})
        if 25*(2*total+extra) >= 224*(p-1):
            forced.add(k)
    return forced


def impossible_clique(keys, pairs, forced):
    """Three real or four complex labels cannot be equidistant."""
    for k in (3, 4):
        for group in combinations(keys, k):
            if k == 3 and not ''.join(group).isdigit():
                continue
            if all(edge(u, v, pairs) in forced for u, v in combinations(group, 2)):
                return True
    return False


def excludes(table, weights, exception=None):
    """Convexity certificate, optionally assuming one specified non-root."""
    target = sum((3 if i == exception else 2)*w for i, w in weights)
    assert all(w >= 0 and 0 <= i < len(table[0])-1 for i, w in weights)
    return all(2*sum(row[i]*w for i, w in weights) < target*row[-1] for row in table)


# These eight combinations supplement the search with weights up to three.
EXTRA = {
    ('00123', 3): [(0, 21), (1, 33), (2, 51), (3, 10)],
    ('Aaaaa', None): [(0, 1), (2, 7)],
    ('0101A', None): [(0, 5), (1, 3), (3, 1), (5, 1)],
    ('01023', None): [(0, 37), (1, 42), (2, 35), (3, 8), (4, 20)],
    ('01A11', None): [(0, 7), (1, 1), (3, 2), (5, 1)],
    ('AaAAB', None): [(0, 1), (4, 3), (5, 4)],
    ('11123', 3): [(0, 1), (1, 8), (2, 1), (3, 22), (4, 36)],
    ('11123', 4): [(1, 3), (3, 6), (4, 10)],
}


def certificate(word, table, exc=None):
    if (word, exc) in EXTRA:
        assert excludes(table, EXTRA[word, exc], exc)
        return True
    for k in (1, 2, 3):
        for idx in combinations(range(len(table[0])-1), k):
            if exc is not None and exc not in idx:
                continue
            for weights in product((1, 2, 3), repeat=k):
                if excludes(table, list(zip(idx, weights)), exc):
                    return True
    return False


def check_word(seq, signs):
    word = name(seq)
    keys, pairs, mult = labels(seq)
    if sizes(seq) == (1, 0):
        assert all(x*x < 2*y*y for x, y in vertices(seq))
        for t in (-1, 1):
            if all(a*t+b <= 0 for a, b in rows(seq)):
                signs.append((word, t))
        return 'scalar'
    forced = forced_by_mean(pairs, mult)
    if impossible_clique(keys, pairs, forced):
        return 'excluded'
    table = [distances(seq, v) for v in vertices(seq)]
    if certificate(word, table):
        return 'excluded'
    for i, k in enumerate(pairs):
        if k not in forced and certificate(word, table, i):
            forced.update({k, conjugate(k, pairs)})
    if impossible_clique(keys, pairs, forced):
        return 'excluded'
    if word in ('AaAAA', 'AaAaaa'):
        assert 'Aa' in forced
        # The coefficient of Im(A) has modulus > 3.3 for some r.
        assert any(10*(abs(y)-len(seq)) > 33*SCALE for x, y, c in rows(seq))
        return 'imaginary'
    if word in ('11122', '11212', '111212', '121122'):
        assert '12' in forced
        # S is the coefficient of the second label.
        S = [y for x, y, c in list(rows(seq))[::2]]
        assert min(S)+len(seq) < -2*SCALE and max(S)-len(seq) > SCALE
        return 'repeated'
    for u in keys:
        if not u.isdigit():
            continue
        diffs = [v for v in word if v != u]
        if len(diffs) == 1:
            return 'one'
        if len(diffs) == 2 and all(edge(u, v, pairs) in forced for v in diffs):
            v, w = diffs
            assert v != w or not v.isdigit()
            return 'two'
    raise AssertionError((word, forced))


def check_grid(p):
    """For two distinct frequencies the unit amplitudes must be equal real."""
    # Normalize to {1,j} up to signs and exchange, conjugating amplitudes
    # as needed. The two chord tests make the conclusion invariant.
    N = 128
    reps = {min(j, p-j, pow(j, -1, p), p-pow(j, -1, p))
            for j in range(2, p-1)}
    assert reps == ({2, 3} if p == 11 else {2, 3, 5})
    # x[f][i][r] is the scaled doubled cosine for phase i/N and frequency f.
    x = {f: [[trig(N*p, (p*i+N*f*r) % (N*p))[0] for r in range(1, p)]
              for i in range(N)] for f in reps | {1}}
    for f in reps:
        for i, j in product(range(N), repeat=2):
            vals = [a+b for a, b in zip(x[1][i], x[f][j])]
            # Range enlargement < 8*pi/128 < 0.197, plus 4 rounding units.
            if max(vals)-min(vals) <= 4999*SCALE//1000+4:
                # Chord length < .9 for either conjugation of the second phase.
                for t in (i-j, i+j):
                    assert 100*(2*SCALE-trig(N, t % N)[0]+1) < 81*SCALE


def check(p):
    signs = []
    totals = Counter(check_word(seq, signs) for seq in patterns(p))
    assert totals == ({'scalar': 6, 'excluded': 134, 'imaginary': 1,
                       'one': 3, 'repeated': 2, 'two': 18}
                      if p == 11 else
                      {'scalar': 12, 'excluded': 93, 'imaginary': 1,
                       'one': 3, 'repeated': 2, 'two': 12}), totals
    assert signs == ([('00001', -1), ('00001', 1), ('01111', -1)]
                     if p == 11 else
                     [('000001', -1), ('000001', 1), ('000101', -1),
                      ('010011', -1), ('011101', -1), ('011111', -1)]), signs
    check_grid(p)
    print(p, sum(totals.values()), dict(totals), signs)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    assert trig(14, 1)[0]+1 < 1801938*SCALE//10**6
    for p in (11, 13):
        check(p)
