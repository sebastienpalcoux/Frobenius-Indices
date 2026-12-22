"""Isolate the real roots and certify the ordering of the largest ones."""
from fractions import Fraction as F
from small_primes import trig, SCALE
from math import gcd
cases = [
    (7,(-13,19,-8,1)), ('H13',(3,-5,1)), ('EH',(-5,17,-8,1)),
    (8,(7,-6,1)),(9,(-17,24,-9,1)),('H17',(2,-5,1)),
    (10,(11,-7,1)), ('alpha',(-5,12,-7,1)),
    (11,(-89,210,-183,74,-14,1)),(12,(6,-6,1)),
    (13,(233,-654,717,-394,115,-17,1)),('H21',(1,-5,1)),
    (14,(-29,31,-10,1))]
def ev(poly,x):
    v=0
    for c in reversed(poly): v=x*v+c
    return v
def isolate(poly):
    roots=[]
    for i in range(500):
        a,b=F(i,100), F(i+1,100)
        s=ev(poly,a)
        if s*ev(poly,b)>=0: continue
        for _ in range(16):
            m=(a+b)/2
            if s*ev(poly,m)>0:a=m
            else:b=m
        roots.append((a,b))
    assert len(roots)==len(poly)-1
    return roots
def order():
    last=4
    for n,p in cases:
        roots=isolate(p)
        assert roots[0][0]>0 and roots[-1][0]>last
        last=roots[-1][1]
        assert sum(a>4 for a,b in roots)==(2 if n==13 else 1)
        if isinstance(n,int):
            cos=[trig(n,j)[0] for j in range(1,n//2+1) if gcd(j,n)==1]
            assert len(cos)==len(roots)
            for (a,b),c in zip(roots,sorted(cos)):
                assert a < 3+F(c+1,SCALE) and 3+F(c-1,SCALE) < b
        print(n,roots[-1])
    assert last<F(4801938,1000000)
def mod19():
    for p,roots in [((-19,24,-9,1),[0,13,15]), ((11,-7,1),[8,18]),
                    ((-17,24,-9,1),[6,10,12])]:
        assert [x for x in range(19) if ev(p,x)%19==0]==roots
    for a,r,k,b in [(6,5,2,16),(13,20,9,10)]:
        c=[2,a-2]
        for _ in range(2,r+1):c.append(((a-2)*c[-1]-c[-2])%19)
        assert c.index(2,1)==r and (2+c[k])%19==b
        if r==20:assert {(2+c[j])%19 for j in range(1,r) if gcd(j,r)==1}=={8,10,13,15}
if __name__=='__main__':
    order()
    mod19()
