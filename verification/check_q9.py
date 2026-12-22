"""Rational checks for the exclusion of q = 3 + 2 cos(2 pi/9).

All endpoints are rational. The proofs use no search over graphs or rings.
Run with Python 3.10 or later and assertions enabled.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Please enable assertions.")

def cubic(x):
    return x**3-9*x*x+24*x-17

lo, hi = F('2.128870'), F('2.128871')
assert cubic(lo*lo) < 0 < cubic(hi*hi)
assert F('4.532') < lo*lo < hi*hi < F('4.533')
# F is a cubic with roots in the following three disjoint intervals.
for a,b in [('4.53','4.54'),('3.34','3.35'),('1.12','1.13')]:
    assert cubic(F(a))*cubic(F(b)) < 0
assert F('4.54') * F('1.27')**2 < F('3.34') * F('1.5')**2
assert F('4.54') * F('1.27')**2 < F('1.12') * F('2.6')**2

# Multiaffine forms in t,s and the three conjugate bounds attain
# their extrema on the vertices of the rectangular box.
ts = (F('1.532'),F('1.533'))
ss = (ts[0]**2-2,ts[1]**2-2)
for t,s,e,f,g in product(ts, ss, (1,F('1.27')), (-F('1.5'),F('1.5')),
                         (-F('2.6'),F('2.6'))):
    assert -6 < e+f+g < 6
    assert -9 < (2*t+s)*e + (s-t)*f - (t+2*s)*g < 18
    assert -9 < (t+2*s)*e - (2*t+s)*f + (t-s)*g < 18
for a,b,c in product(range(-1,2),range(2),range(2)):
    if a+b*ts[0]+c*ss[0]<=F('1.27') and a+b*ts[1]+c*ss[1]>=1:
        assert (a,b,c)==(1,0,0)
print("Initial weights verified.")

def arms(delta):
    def phi(x):
        assert 0 <= x < delta
        return 1/(delta-x)
    p1=phi(0)
    p2=phi(p1)
    p3=phi(p2)
    p4=phi(p3)
    b1=phi(2*p1)
    b2=phi(b1)
    return p1,p2,p3,p4,b1,b2

# All the lower bounds formed by iterating phi and adding positive
# terms decrease with delta. Check their minima at the right endpoint.
p1,p2,p3,p4,b1,b2=arms(hi)
phi=lambda a: 1/(hi-a)
bounds=(p3+2*p1+p2, p2+p1+phi(3*p1), p3+p1+phi(p1+p4),
        p3+p1+phi(2*p2), 2*p3+b1, p3+2*b2, 2*p3+phi(phi(p1+p2)),
        p4+p1+phi(p1+p3))
assert min(bounds)>hi
l1,l2,l3,l4,h1,h2=arms(lo)
assert l3+l1+1/(lo-l1-l3)<lo
assert b2>l4 and p2+p3>l4+l1
# r is the smaller positive solution of r+1/r=delta.
r,R=F('0.6997'),F('0.6998')
assert R+1/R < lo < hi < r+1/r
for length in [4,6,8]:
    assert p3+2*(r+r**(length-1))/(1+R**length) > hi

def leaf(delta):
    return 1/(delta*(delta**2-3))
assert l3<F('0.662')<lo-h2-(hi+leaf(lo))/(lo**2-1)
assert hi-b2-(lo+leaf(hi))/(hi**2-1)<F('0.664')<p4
assert hi-b2-(lo+2*leaf(hi))/(hi**2-1)<F('0.58')<p3
print("Cycle, branch and Gram comparisons verified.")

def residues(z):
    return tuple(t % 17 for t in (z*z-6*z+7,z**3-8*z*z+19*z-13,
                                   z*z-5*z+3,z**3-8*z*z+17*z-5,cubic(z)))
assert residues(10)==(13,3,2,8,0)
assert residues(11)==(11,15,1,1,13)
assert all((cubic(t)-t*(t-10)*(t+1))%17==0 for t in range(17))
assert [t for t in range(17) if ((t-2)**4-4*(t-2)**2+2)%17==0]==[7,10,11,14]
print("Residues modulo 17 verified.")

