"""Exact initial-path bounds and the three norm-prime tests."""
from itertools import product
from math import gcd,prod
from local_checks import I,F,polys,evaluate
from small_primes import trig,SCALE as B

def check(p):
    d=p//2
    def cosine(i):
        x=trig(p,i%p)[0]
        return I(F(x-1,B),F(x+1,B))
    D=[[cosine(i*j) for j in range(1,d+1)] for i in range(1,d+1)]
    Q=[3+r[0] for r in D]
    norm=prod(Q)
    assert norm>-polys[str(p)][0]*(-1)**(d+1)-1
    assert norm<(-1)**d*polys[str(p)][0]+1
    assert 0<prod(x-1 for x in Q)<2
    upper=(Q[0]-2)/2
    E=[upper*(Q[0]/r).sqrt() for r in Q]
    assert all(sum((2-x)*u for x,u in zip(row,E))<3*p for row in D)
    keep=[]
    Dc=[[trig(p,i*j%p)[0] for j in range(1,d+1)] for i in range(1,d+1)]
    for v in product(range(-2,3),repeat=d):
        err=sum(map(abs,v))
        def embedding(row):
            t=sum(a*x for a,x in zip(v,row))
            return I(F(t-err,B),F(t+err,B))
        e=embedding(Dc[0])
        if e<1 or e>upper: continue
        cap=1+Q[0]*(e-1)
        for row,r in zip(Dc,Q):
            y=embedding(row)
            z=1+r*(y-1)
            if r*y*y>Q[0]*e*e or z>cap or -z>cap: break
        else:keep.append(v)
    assert keep==[(-1,)*d]
    print(p,5**d,keep)

def residues():
    candidates=[(-13,19,-8,1),(3,-5,1),(7,-6,1),(-5,17,-8,1),
                (-17,24,-9,1),(2,-5,1),polys['10'],polys['alpha'],
                polys['11'],(6,-6,1),polys['13']]
    for j,p,z,t,r,k in [(6,11,7,8,12,5),(8,89,50,79,9,2),(10,233,50,8,116,3)]:
        f=candidates[j]
        assert abs(f[0])==p
        assert evaluate(f,z)%p==0
        assert all(evaluate(g,z)%p for g in candidates[:j])
        assert all(evaluate(g,t)%p for g in candidates[:j+1])
        assert sum(i*a*z**(i-1) for i,a in enumerate(f) if i)%p
        C=[2,z-2]
        for i in range(2,r+1):
            C.append(((z-2)*C[-1]-C[-2])%p)
        assert C.index(2,1)==r and (2+C[k])%p==t
        assert gcd(k,r*p)==1 and gcd([5,11,13][[6,8,10].index(j)],r*p)==1
        print('norm prime and residues',p,z,t,r,k)

if __name__=='__main__':
    for p in [11,13]:check(p)
    residues()
