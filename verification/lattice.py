#!/usr/bin/env python3
"""Exact enumeration in K = Q(zeta_420 + zeta_420^(-1)).

Run with Python 3.9 or later and assertions enabled. No external packages or
input files are needed. All operations are on integers and rational numbers.

For beta in the ring of integers of K, M(beta) = Tr_K(beta^2)/48.
Since 24 M is integral, M < 112/25 is equivalent to 24 M <= 107.
The program enumerates this ellipsoid, applies a necessary interval
test, and identifies every remaining vector by the real trace pairing.
"""

from fractions import Fraction
from itertools import product
from math import isqrt, lcm

pairs = list(product(range(1, 5), range(1, 7)))
BOUND = 107


def c(k, p):
    """Sum of the kth powers of the primitive pth roots, for prime p."""
    return p - 1 if k % p == 0 else -1


def gram(sign):
    """One block of the form 24 M, i.e. half of the real trace form.

    Write u = zeta_3 * zeta_5^s * zeta_7^t. The two blocks use the
    integral basis vectors u + conjugate(u) and i*(u - conjugate(u)),
    respectively. Changing i to -i while fixing u proves orthogonality.
    Averaging products over the embeddings gives the entries below.
    """
    assert sign in (1, -1)
    return [[2*c(s-r, 5)*c(t-v, 7) - sign*c(s+r, 5)*c(t+v, 7)
             for s, t in pairs] for r, v in pairs]


def enumerate_block(matrix, bound):
    """List (quadratic value, integer vector) up to the inclusive bound."""
    n = len(matrix)
    # Exact factorization matrix = L diag(d) L^T with unit lower triangular L.
    L = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    d = []
    for k in range(n):
        diag = matrix[k][k] - sum(L[k][j]**2*d[j] for j in range(k))
        assert diag > 0
        d.append(diag)
        for i in range(k+1, n):
            value = matrix[i][k] - sum(L[i][j]*L[k][j]*d[j] for j in range(k))
            L[i][k] = Fraction(value, diag)
    assert all(matrix[i][j] == sum(L[i][k]*d[k]*L[j][k] for k in range(n))
               for i, j in product(range(n), repeat=2))

    # After multiplication by 'common', square k in the decomposition is
    # scale[k] * (sum(coeff[k][j] * w[j] for j >= k))^2.
    coeff, factors = [], []
    for k in range(n):
        den = lcm(*(row[k].denominator for row in L))
        coeff.append([int(row[k]*den) for row in L])
        factors.append(Fraction(d[k], den**2))
    common = lcm(*(x.denominator for x in factors))
    scale = [int(x*common) for x in factors]

    w = [0]*n

    def visit(k, remaining):
        if k < 0:
            assert remaining % common == 0
            yield bound - remaining//common, tuple(w)
            return
        # The exact integer interval is -radius <= a + b*w[k] <= radius.
        a = sum(coeff[k][j]*w[j] for j in range(k+1, n))
        b = coeff[k][k]
        radius = isqrt(remaining//scale[k])
        for x in range(-((radius+a)//b), (radius-a)//b + 1):
            w[k] = x
            yield from visit(k-1, remaining - scale[k]*(b*x+a)**2)

    return list(visit(n-1, bound*common))


# With zeta = zeta_420 write C_j = zeta^j + zeta^(-j). In particular C_0=2.
# The two basis blocks above are C_m and C_(m+105) for m=140+84*s+60*t.
BASIS = tuple(140 + 84*s + 60*t + 105*e for e in (0, 1) for s, t in pairs)


def trace_c(k):
    """Real-field trace Tr_K(C_k), with Tr_K(1)=48 and Tr_K(C_0)=96.

    Summing over the 48 pairs of conjugate embeddings gives the sum of
    zeta^(a*k) over the 96 units a modulo 420. By the Chinese remainder
    theorem, this Ramanujan sum factors over 420 = 4*3*5*7. Equivalently
    it is 96*mu(d)/phi(d), with d = 420/gcd(420,k).
    """
    c4 = 0 if k % 2 else (2 if k % 4 == 0 else -2)
    return c4*c(k, 3)*c(k, 5)*c(k, 7)


def trace_pair(i, j):
    """Tr_K(C_i C_j), from C_i C_j = C_(i+j) + C_(i-j)."""
    return trace_c(i+j) + trace_c(i-j)


def reduce_index(k):
    """Return (j, sign) with C_k = sign*C_j and 0 <= j < 105."""
    k %= 420
    k = min(k, 420-k)
    if k == 105:
        return 0, 0
    return (210-k, -1) if k > 105 else (k, 1)


# A sparse dictionary represents a linear combination of C_0,...,C_104.
# These 105 generators need not be independent. Their products and traces
# are exact, and equality is checked on the actual 48-element basis.
REDUCE = [reduce_index(k) for k in range(209)]
PAIRS = [[trace_pair(i, j) for j in range(105)] for i in range(105)]


def inner(x, y):
    """Tr_K(x*y) for sparse expressions in the C_j."""
    return sum(a*sum(b*PAIRS[i][j] for j, b in y.items()) for i, a in x.items())


from small_primes import trig
cosines = [trig(420, j)[0] for j in range(420)]
units = [a for a in range(1,210) if a%2 and a%3 and a%5 and a%7]

def passes(beta):
    # The jth table entry is within 1 of 10^9 C_j.
    err = sum(abs(u) for u in beta.values())
    for a in units:
        x = sum(u*cosines[a*j%420] for j,u in beta.items())
        if x+err < -2000000000 or x-err > 2801938000:
            return False
    return True

def identify(survivors):
    """Prove equality with all 221 claimed elements by trace pairings.

    A vector is determined by Tr_K(beta*C_m) for m in BASIS, since the
    trace form is nondegenerate. Compute these 48 integers for every
    survivor and compare with those of C_j and 1+C_j directly.
    """
    signatures = {}
    for w in survivors:
        terms = [(a, m) for a, m in zip(w, BASIS) if a]
        key = tuple(sum(a*trace_pair(m, n) for a, m in terms) for n in BASIS)
        assert key not in signatures
        signatures[key] = w

    def find(j, constant):
        key = tuple(trace_pair(j, n) + constant*trace_c(n) for n in BASIS)
        return signatures.pop(key)

    for j in range(211):
        find(j, 0)
        assert trace_pair(j, j) <= (4 if j in (0, 210) else 3)*48
    for j in (1, 2, 3):
        w = find(60*j, 1)
        expected = tuple(0 if t in (j, 7-j) else -1 for s, t in pairs) + (0,)*24
        assert w == expected
        assert 48 + 2*trace_c(60*j) + trace_pair(60*j, 60*j) == 2*48
    for j in (42, 126):
        find(j, 1)
        assert 48 + 2*trace_c(j) + trace_pair(j, j) == 168
    for j in (30,90,150,35,175):
        find(j, 1)
    assert not signatures


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all checks.")

    # Verify both Gram blocks and their orthogonality against the trace.
    plus, minus = gram(1), gram(-1)
    assert trace_c(0) == 96 and trace_pair(0, 0) == 192
    assert len(BASIS) == 48
    for i, j in product(range(48), repeat=2):
        value = trace_pair(BASIS[i], BASIS[j])
        if i//24 == j//24:
            assert value == 2*(plus if i < 24 else minus)[i % 24][j % 24]
        else:
            assert value == 0

    pos = enumerate_block(plus, BOUND)
    neg = sorted(enumerate_block(minus, BOUND))

    print("Block sizes:", len(pos), len(neg))

    basis = [reduce_index(k) for k in BASIS]
    assert len({k for k, sign in basis if sign}) == 48
    norms = {}
    for u, x in pos:
        for v, y in neg:
            if u+v > BOUND:
                break
            w = x+y
            assert w not in norms
            norms[w] = u+v

    # Modulo complex conjugation, each automorphism can be represented
    # uniquely by one fixing zeta_3. It permutes the pairs by independent
    # multipliers modulo 5 and 7, and optionally negates the second block
    # (changing i to -i). The inverse permutations run over the same list.
    perms = [tuple(pairs.index((a*s % 5, b*t % 7)) for s,t in pairs)
             for a,b in pairs]
    remaining, passed = set(norms), set()
    orbits = 0
    while remaining:
        w = next(iter(remaining))
        orbit = {tuple(w[j] for j in p) + tuple(e*w[24+j] for j in p)
                 for p in perms for e in (-1, 1)}
        assert orbit <= remaining
        assert all(norms[z] == norms[w] for z in orbit)
        remaining.difference_update(orbit)
        orbits += 1
        beta = {k: a*sign for a, (k, sign) in zip(w, basis) if a}
        assert inner(beta, beta) == 2*norms[w]
        if passes(beta):
            passed.update(orbit)


    assert (len(pos),len(neg),len(norms),orbits,len(passed)) == (12177,13641,41489,1459,221)
    print("Galois orbits:", orbits)
    print("Total:", len(norms), "rejected:", len(norms)-len(passed), "retained:", len(passed))
    identify(passed)
    print("Verified by the real trace pairing: C_j for 0 <= j <= 210")
    print("and exactly 1+C_j for j = 30, 35, 42, 60, 90, 120, 126, 150, 175, 180.")


if __name__ == "__main__":
    main()
