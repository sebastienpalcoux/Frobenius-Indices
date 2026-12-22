"""Exact trace inequality on [-2,2.801938] for the shifted candidates."""
from fractions import Fraction as F
from math import prod

def factors(x):
    return (x-2, x*x-x-5, x*x-x-4, x**3-3*x*x-4*x+13)

def slopes(x):
    return (1,2*x-1,2*x-1,3*x*x-6*x-4)

E = [174,696,71,864]

def numerator(x):
    fs = factors(x)
    return 2000*x*prod(fs) + sum(e*df*prod(fs[:j]+fs[j+1:])
                   for j,(e,df) in enumerate(zip(E,slopes(x))))

def check():
    assert __debug__
    lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(5))
    assert F(6931,10000) < lo < lo+F(18,8*11*3**11) < F(6932,10000)
    points = [-2000000,-1952803,-1601885,-1389780,172372,1777832,
              2111438,2533320,2590561,2758940,2801938]
    ks = [420,953,2484,3668,5063,1893,-170,-2827,-3228,-4557,-4872]
    for j,(a,k) in enumerate(zip(points,ks)):
        x = F(a,10**6)
        y = x+F(int(0<j<10),10**6)
        assert x==y or numerator(x)*numerator(y)<0
        assert all(u*v>0 for u,v in zip(slopes(x),slopes(y)))
        assert (x-1)*(y-1)>0
        upper = prod(max(abs(u),abs(v))**e
                     for u,v,e in zip(factors(x),factors(y),E))
        assert upper < F(2)**k
        assert 1000*max(x*x,y*y)+F(max(6931*k,6932*k),10000)<4480
    print("Verified both endpoints and all nine critical points.")

if __name__ == "__main__":
    check()
