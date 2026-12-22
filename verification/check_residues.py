#!/usr/bin/env python3
"""Verify the polynomial, residue, path, weight and group calculations.

Python 3.9+ standard library. All calculations are exact.
Polynomial tuples are in descending coefficient order.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import gcd, isqrt

P = {
    'Q': (1, -6, 7),
    'G': (1, -8, 19, -13),
    'H': (1, -5, 3),
    'E': (1, -8, 17, -5),
}

def evaluate(poly, x):
    s = 0
    for c in poly:
        s = x*s+c
    return s

def product(f, g):
    h = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i+j] += a*b
    return tuple(h)

def shift(f, k):  # f(T+k)
    g = (f[0],)
    for c in f[1:]:
        g = product(g, (1, k))
        g = g[:-1] + (g[-1]+c,)
    return g

def residue_test():
    assert shift((1,-2,-1),-2)==P['Q']
    assert shift((1,1,-2,-1),-3)==P['G']
    assert shift((1,-1,-3),-2)==P['H']
    assert shift((1,-2,-3,5),-2)==P['E']
    for name, f in P.items():
        assert f[0] == 1 and len(f) in (3,4)
        assert all(evaluate(f,n) != 0 for n in range(-abs(f[-1]),abs(f[-1])+1))
    for key, lo, hi in [('G', 424, 425), ('H', 430, 431),
                        ('E', 437, 438), ('Q', 441, 442)]:
        # The signs separate the four largest roots. Each polynomial
        # has strictly positive derivative for real inputs above four.
        assert all(t > 0 for t in shift(P[key], 4)[:-1])
        assert evaluate(P[key], F(lo, 100)) < 0 < evaluate(P[key], F(hi, 100))
    # Rows are Q(x), G(x), H(x), E(x), and the determinant of the
    # length-four arm D4(x) = x^2 - 3x + 1, all reduced modulo ell.
    residues = {
        (7, -1): (0, 1, 2, 4, 5),
        (7, 5): (2, 0, 3, 5, 4),
        (13, 11): (10, 0, 4, 12, 11),
        (13, 6): (7, 3, 9, 12, 6),
    }
    print("Prime, x, residues of Q, G, H, E, D4, reduced order")
    for ell, a, other, order, name, comp, roots in [
        (7,-1,5,8,'Q',['G'],[0,-1]),
        (13,11,6,12,'G',[],[0,10,11])]:
        assert (a+other-4)%ell==0
        assert abs(P[name][-1])==ell
        g=(1,)
        for root in roots:
            g=product(g,(1,-root))
        assert len(g)==len(P[name]) and all((v-w)%ell==0 for v,w in zip(g,P[name]))
        for x, expected in [(a,[name]),(other,comp)]:
            actual=[key for key, f in P.items() if evaluate(f,x)%ell==0]
            row = tuple(evaluate(f, x) % ell for f in P.values())
            arm = evaluate((1, -3, 1), x) % ell
            assert row + (arm,) == residues[ell, x]
            assert (x-2)**2 % ell == (2 if ell == 7 else 3)
            assert actual==expected
            assert x%ell not in (0,1,2) and (x*x-3*x+1)%ell != 0
            # Compute the order of X modulo X^2-(x-2)X+1.
            # X is invertible, and the discriminant is nonzero.
            assert ((x-2)**2-4)%ell != 0
            u,v=1,0
            for n in range(1,order+1):
                u,v=-v%ell,(u+(x-2)*v)%ell
                if (u,v)==(1,0):
                    break
            assert (u,v)==(1,0) and n==order and order%4==0
            print(f"  {ell:2}  {x:2}  {row}  {arm:2}  {n:2}")
        assert gcd(order,ell)==1

def sqrt_bounds(x):
    assert x>0
    scale=10**14
    u=isqrt(x.numerator*scale**2//x.denominator)
    return F(u,scale), F(u+1,scale)

def paths(name, x, y):
    # The value lies between x and y. Above 4 both polynomials increase.
    assert 4<x<y and evaluate(P[name],x)<0<evaluate(P[name],y)
    # Positive nonconstant coefficients after shifting by 4 certify
    # strict increase on (4,infinity), hence the root isolation above.
    assert all(c > 0 for c in shift(P[name], 4)[:-1])
    lo,hi=sqrt_bounds(x)[0],sqrt_bounds(y)[1]
    r=(lo-sqrt_bounds(y-4)[1])/2
    R=(hi-sqrt_bounds(x-4)[0])/2
    b=[F(0)]  # lower bounds for p_i
    for _ in range(4):
        b.append(1/(hi-b[-1]))
    assert 3*r>hi and 2/hi>R
    if name=='Q':
        # The conjugate of q is 6-q. The function t/(6-t) increases
        # on (4,6), and q < y. Both sides of the desired bound are positive.
        assert y < 6 and y/(6-y) < F(7, 4)**2
        assert y-2 < F(5, 2)  # 1+sqrt(2) < 5/2
        # The lower estimate for both integral coefficients u,v exceeds -1.
        assert -(F(7, 4)-1)*F(5, 2)/2 == F(-15, 16) > -1
        print("Q weight bound: sqrt(q/q_bar) < 7/4.")
        assert 2*r+b[3]>hi and r+b[3]+b[4]>hi and r+2*b[4]>hi
        # The identities 3p_1+p_3=lambda and 3p_4=lambda.
        # In terms of X=lambda^2 these are
        # 3(X-2)+(X-1)=X(X-2) and 3(X-2)=X^2-3X+1.
        assert (1,-2-3-1,6+1)==P['Q']
        assert (1,-3-3,1+6)==P['Q']
    else:
        assert 2*r+b[2]>hi and r+b[2]+b[3]>hi
        assert 3*b[1]+b[2]>hi and 3*b[3]>hi
        assert y < F(17, 4)
        for key in ('H','E','Q'):
            assert evaluate(P[key],F(43,10))<0
    print(name, "path inequalities verified.")

# Permutations are tuples of images of 0,...,n-1. Thus point 5 in
# the A5 example has index 4. Composition acts from right to left.
def compose(a, b):
    return tuple(a[i] for i in b)


def sign(a):
    inversions = sum(a[i] > a[j] for i in range(len(a))
                     for j in range(i+1, len(a)))
    return (-1)**inversions


def conjugate(g, t):
    """Return t^(-1) g t."""
    inverse = tuple(t.index(j) for j in range(len(t)))
    return compose(inverse, compose(g, t))


def fixed(g):
    return sum(i == j for i, j in enumerate(g))


def classes(group):
    remaining = set(group)
    while remaining:
        g = min(remaining)
        orbit = {conjugate(g, t) for t in group}
        assert orbit <= remaining
        remaining -= orbit
        yield orbit


def centralizer_order(group, g):
    return sum(compose(t, g) == compose(g, t) for t in group)


def real_cube_sum(exponents):
    """Evaluate a real sum of cube roots by 1 + omega + omega^2 = 0."""
    terms = Counter(k % 3 for k in exponents)
    assert terms[1] == terms[2]
    return terms[0] - terms[1]


def alternating_example():
    identity = tuple(range(5))
    group = {a for a in permutations(identity) if sign(a) == 1}
    stabilizer = {a for a in group if a[4] == 4}
    assert (len(group), len(stabilizer)) == (60, 12)
    # The orbit of (1,2,3) consists of all 60 ordered distinct triples.
    assert {a[:3] for a in group} == set(permutations(identity, 3))

    g = (1, 2, 0, 3, 4)  # (123)
    t = (1, 0, 2, 4, 3)  # (12)(45)
    assert g in stabilizer and t in group
    assert compose(compose(g, g), g) == identity
    assert conjugate(g, t) == compose(g, g)
    z = fixed(g)
    f = centralizer_order(group, g)
    assert (z, f, F(f, z)) == (2, 3, F(3, 2))

    # Multiplicity is the number of classes with the specified character.
    for subgroup, sizes in ((group, [20]), (stabilizer, [4, 4])):
        target = {a for a in subgroup if fixed(a) == z}
        matching = [C for C in classes(subgroup) if C & target]
        assert set().union(*matching) == target
        assert sorted(map(len, matching)) == sizes

    # The four elements of order dividing two form the kernel K of a
    # character of H=A4. Give each element of g^j K the exponent j mod 3.
    klein = {a for a in stabilizer if compose(a, a) == identity}
    assert len(klein) == 4
    powers = (identity, g, compose(g, g))
    exponent = {compose(h, a): j for j, h in enumerate(powers) for a in klein}
    assert set(exponent) == stabilizer
    assert all(exponent[compose(a, b)] == (exponent[a]+exponent[b]) % 3
               for a in stabilizer for b in stabilizer)

    # Transport the fiber from 5 to each g-fixed point. For bm* the
    # character is the sum of the two eigenvalues. For bb* each fixed
    # fiber contributes its eigenvalue times its complex conjugate.
    lifts = (identity, t)
    assert {a[4] for a in lifts} == {i for i in identity if g[i] == i}
    phases = [exponent[conjugate(g, a)] for a in lifts]
    assert phases == [1, 2]
    w = real_cube_sum(phases)
    bb = real_cube_sum(j-j for j in phases)
    assert (w, bb) == (-1, 2) and w*w == 1 < z*bb == 4
    print("A5: multiplicities 1 and 2, f_2/2 = 3/2, w^2 = 1, z*chi(bb*) = 4.")


def symmetric_example():
    identity = tuple(range(3))
    group = set(permutations(identity))

    def standard(g):
        return fixed(g)-1

    # The trivial, sign and standard characters form an orthonormal basis.
    chars = (lambda g: 1, sign, standard)
    conjugacy_classes = list(classes(group))
    assert len(chars) == len(conjugacy_classes) == 3
    for i, a in enumerate(chars):
        for j, b in enumerate(chars):
            assert sum(a(g)*b(g) for g in group) == len(group)*(i == j)
    by_size = {len(C): standard(min(C)) for C in conjugacy_classes}
    assert by_size == {1: 2, 3: 0, 2: -1}
    assert all(standard(g)**2 == sum(a(g) for a in chars) for g in group)
    assert sorted(standard(min(C))**2 for C in conjugacy_classes) == [0, 1, 4]
    # The trivial representation occurs exactly once in the third power.
    assert sum(standard(g)**3 for g in group) == len(group)
    z = standard(identity)**2
    f = centralizer_order(group, identity)
    assert (z, f, F(f, z)) == (4, 6, F(3, 2))
    w = standard(identity)  # b is trivial, hence chi(bb*)=1
    assert w*w == z == 2**2 and F(w, z) == F(1, 2)
    assert sum((a(identity)*w)**2 for a in chars) == z*f
    print("S3: multiplicity 1 on each side, f_4/4 = 3/2, w^2 = 4, w/4 = 1/2.")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    residue_test()
    paths("Q",F(4414213,10**6),F(4414214,10**6))
    paths("G",F(4246979,10**6),F(4246980,10**6))
    alternating_example()
    symmetric_example()
    print("All checks passed.")
if __name__=="__main__":
    main()
