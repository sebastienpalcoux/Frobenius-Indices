"""Exact checks for the spectral restriction on q_n, 15 <= n <= 23."""
from math import gcd, isqrt
from check_interval import cases, ev, mod19
from local_checks import F, I
from small_primes import trig, SCALE

# Coefficients in increasing order.  Work with X = 3 + z + z^(-1).
def subtract(a,b):
    c=list(a)+[0]*max(0,len(b)-len(a))
    for i,x in enumerate(b): c[i]-=x
    while c and not c[-1]:c.pop()
    return c

def step(a,b):
    return subtract([0]+a,subtract(b,[-3*x for x in a]))

def divide(a,b):
    assert b[-1]==1
    c=[0]*(1+len(a)-len(b))
    while len(a)>=len(b):
        i=len(a)-len(b)
        c[i]=a[-1]
        a=subtract(a,[0]*i+[x*a[-1] for x in b])
    assert not a
    return c

def minimal():
    # S_j = (z^(j+1)-z^(-j-1))/(z-z^(-1)).
    # For n=2m use S_(m-1), for n=2m+1 use S_m+S_(m-1).
    S=[[1],[-3,1]]
    for _ in range(2,13): S.append(step(S[-1],S[-2]))
    P={}
    for n in range(3,25):
        m=n//2
        h=S[m-1] if n%2==0 else subtract(S[m],[-x for x in S[m-1]])
        for d,p in P.items():
            if n%d==0:h=divide(h,p)
        assert len(h)==1+sum(gcd(i,n)==1 for i in range(1,n))//2
        P[n]=h
    for n,f in cases:
        if type(n)==int: assert tuple(P[n])==f
    return P

def local_limits():
    def vals(n):
        t=trig(n,1)[0]
        q=3+I(F(t-1,SCALE),F(t+1,SCALE))
        L=q.sqrt()
        r=(L-(q-4).sqrt())/2
        def g(x):return 1/(L-x)
        p=g(0)
        return L-g(p+g(g(p)))-2*r, 2*r+2*p-L
    x=vals(15)[0]
    assert F(21,1000)<x<F(22,1000) and vals(16)[1]<0

def main():
    local_limits()
    P=minimal()
    earlier=[(n,p) for n,p in cases if type(n)!=int]
    rows=[(15,61,14,22,31,2),(16,47,6,7,23,3),
          (17,1597,325,600,94,3),(19,37,11,7,9,2),
          (20,41,21,18,21,4),(21,421,50,148,422,3),
          (22,199,79,91,50,9),(23,28657,325,12127,28656,5)]
    for n,p,s,t,r,k in rows:
        assert all(p%d for d in range(2,isqrt(p)+1))
        assert P[n][0]%p==0 and P[n][0]%(p*p)!=0
        assert ev(P[n],s)%p==0 and ev(P[n],t)%p
        assert sum(i*a*pow(s,i-1,p) for i,a in enumerate(P[n]) if i)%p
        for j,f in earlier+list(P.items()):
            if type(j)==int and (j<7 or j>=n):continue
            assert ev(f,s)%p and ev(f,t)%p
        c=[2,s-2]
        for _ in range(2,r+1):c.append(((s-2)*c[-1]-c[-2])%p)
        assert c.index(2,1)==r and (2+c[k])%p==t
        assert gcd(k,r*p)==gcd(n//2 if n%4==2 else n,r*p)==1
        print(n,abs(P[n][0]),p,s,t,r,k)
    assert P[18]==[-19,24,-9,1]
    mod19()
    for z,allowed in [(6,[9]),(16,[]),(13,[18]),(10,[9])]:
        assert [j for j,f in earlier+list(P.items())
                if (type(j)!=int or 7<=j<=18) and ev(f,z)%19==0]==allowed
    print("The two residue comparisons for n=18 are verified.")
if __name__=='__main__':main()
