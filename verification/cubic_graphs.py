"""The cubic graph test for a^3 - 7a^2 + 12a - 5 = 0.

Run with unmodified Python 3.10 or later.  No third-party packages.
The field is stored in the integral power basis, using rational entries
when needed.  The ordered real embedding is certified by rational intervals.
All bounds on residual sizes and depth are assertions, never truncations.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache

# The cubic field, in the basis 1, a, a^2 with a the largest real root.
class K(tuple):
    def __new__(cls, x=0, y=0, z=0):
        return x if isinstance(x,K) else tuple.__new__(cls,(x,y,z))
    def __add__(u,v):
        return K(*(x+y for x,y in zip(u,K(v))))
    __radd__ = __add__
    def __neg__(u):
        return K(*(-x for x in u))
    def __sub__(u,v): return u+-v
    def __rsub__(u,v): return -u+v
    def __mul__(u,v):
        a,b,c = u
        d,e,f = K(v)
        g = b*f+c*e+7*c*f
        return K(a*d+5*g, a*e+b*d+5*c*f-12*g, a*f+b*e+c*d-12*c*f+7*g)
    __rmul__ = __mul__
    def __truediv__(u,v):
        r = K(v)
        t = sig(r)*sig(sig(r))
        n = t*r
        assert n[1:] == (0,0) and n[0]
        return K(*(F(x,n[0]) for x in u*t))
    def __lt__(u,v): return sign(u-v)<0
    def __le__(u,v): return sign(u-v)<=0
    def __gt__(u,v): return sign(u-v)>0
    def __ge__(u,v): return sign(u-v)>=0

a = K(0,1)
b = K(8,-6,1)
c = 7-a-b
@lru_cache(None)
def sig(u): return K(u[0])+u[1]*b+u[2]*(b*b)
assert sig(b)==c and sig(c)==a
den = 10**17
lo = 465109340893717574
def poly(n): return n**3-7*den*n**2+12*den**2*n-5*den**3
while poly(lo)>0: lo-=1
while poly(lo+1)<0: lo+=1
assert 4*den<lo<5*den and poly(lo)<0<poly(lo+1)
@lru_cache(None)
def sign(u):
    if u==K(): return 0
    x,y,z=u
    low=x*den**2+y*(lo+(y<0))*den+z*(lo+(z<0))**2
    high=x*den**2+y*(lo+(y>0))*den+z*(lo+(z>0))**2
    assert low>0 or high<0
    return 1 if low>0 else -1
def norm(u): return u*sig(u)*sig(sig(u))
assert 0<c<1<b<2<4<a<5
assert norm(a)==K(5) and norm(a-1)==K(-1)

# Bounds by Lagrange interpolation for u<=50, |u'|<=3, |u''|<=5.
def posabs(u): return u if u>0 else -u
B = [K(),K(),K()]
for x,y,z,h in ((a,b,c,50),(b,c,a,3),(c,a,b,5)):
    for i,r in enumerate([y*z,y+z,K(1)]):
        B[i]+=h*posabs(r/((x-y)*(x-z)))
bounds = (18,23,7)
assert all(bd<n+1 for bd,n in zip(B,bounds))
def fac(t): return a if t else K(1)
@lru_cache(None)
def good(u,t):
    if u<=0: return False
    r=u*u*fac(t)
    return sig(r)<=r and sig(sig(r))<=r
pool = [[],[]]
for i,j,k in product(*(range(-n,n+1) for n in bounds)):
    u=K(i,j,k)
    if not (0<u<=50 and -3<=sig(u)<=3 and -5<=sig(sig(u))<=5): continue
    for t in [0,1]:
        if good(u,t): pool[t].append(u)
assert (a-2)*(a-2)*a<4*9*b and (a-2)*(a-2)*a<4*25*c
assert [u for u in pool[1] if 2*u<=a-2]==[K(1)]

# Positive definite conditions on two conjugate eigenvectors.
def pd(M):
    d,e,h=M
    return d>0 and e>0 and d*e>h*h
def sub(M,u):
    d,e,h=M
    v=sig(u)
    w=sig(v)
    return (d-v*v,e-w*w,h-v*w)
def allowed(M,u,t,parent):
    v=u*fac(t)-parent
    return pd(sub(M,u)) and (v==K() or good(v,1-t))

def blocks(M,V,t,p,k,m=K()):
    # New children of p with normalized weights summing to V.
    if k<=0 or not good(V,t) or V<m: return
    if allowed(M,V,t,p): yield [V],sub(M,V)
    if k<2: return
    assert V<=100
    for z in pool[t]:
        if z<m or 2*z>V or not allowed(M,z,t,p): continue
        for block,N in blocks(sub(M,z),V-z,t,p,k-1,z):
            yield [z]+block,N

def layer(M,t,parents,children,edges):
    # Every subset of the new vertices already reached by earlier parents
    # may be shared, subject to the degree and weight bounds.
    i=len(edges)
    if i==len(parents):
        yield children,edges,M
        return
    p,V,k=parents[i]
    if k<0: return
    for j in range(min(k,len(children))+1):
        for S in combinations(range(len(children)),j):
            v=V-sum((children[l] for l in S),K())
            if v==K():
                yield from layer(M,t,parents,children,edges+[S])
            elif v>0:
                for block,N in blocks(M,v,t,p,k-j):
                    ns=S+tuple(range(len(children),len(children)+len(block)))
                    yield from layer(N,t,parents,children+block,edges+[ns])

def visit(E,O,P,t,history,d):
    assert d<20
    nodes[d]=nodes.get(d,0)+1
    for children,edges,M in layer(O if t else E,t,P,[],[]):
        if not children:
            yield history
            continue
        nxt=[]
        for j,z in enumerate(children):
            pp=[P[i][0] for i,S in enumerate(edges) if j in S]
            nxt.append((z,z*fac(t)-sum(pp),4-len(pp)))
        yield from visit(E if t else M,M if t else O,nxt,1-t,history+[edges],d+1)

# x=w_b-w_a, y=w_c-w_a. By the integral traces, X,Y below are integers.
det=(a-b)*(a-c)+(b-c)*(b-c)
assert det==K(13)
cases=[]
graphs=[]
for X,Y in product(range(-6,7),repeat=2):
    x=((a-c)*X-(b-c)*Y)/det
    y=((b-c)*X+(a-b)*Y)/det
    if not (x>0 and y>0 and x+y<1): continue
    E=(K(1)/x,K(1)/y,K())
    O=(K(1)/(b*x),K(1)/(c*y),K())
    E=sub(sub(E,K(1)),a-1)
    O=sub(sub(O,K(1)),a-2)
    if not pd(E) or not pd(O): continue
    cases.append((X,Y))
    assert 9*x>1 and 25*y>1 and 9*x*b>1 and 25*y*c>1
    P=[(a-2,a*(a-2)-a+1,3)]
    nodes={}
    leaves=list(visit(E,O,P,0,[],4))
    assert list(nodes.values()) == ([1,2,2,1,1,1,1,2,3,2] if Y==0 else [1,1,1,3,2])
    print("Weights", (X,Y), "calls by depth", nodes, "trees",len(leaves))
    assert not leaves or Y==0
    graphs.extend(leaves)
print('Pairs',cases)
for graph in graphs:
    print('Edges',graph)

# Check the two rooted trees, described by the neighbors of each odd
# vertex in the list of even vertices. Number vertices by increasing
# distance from the root, using the order of discovery for ties.
def neighbors(graph):
    G=[[(0,)]]*3+graph
    start=[0,0]
    widths=[1]+[1+max(j for S in layer for j in S) for layer in G]
    for j in range(2,len(widths)):
        start.append(start[j-2]+widths[j-2])
    out=[[] for _ in range(sum(widths[1::2]))]
    for i,layer in enumerate(G):
        assert len(layer)==widths[i]
        for p,S in enumerate(layer):
            for q in S:
                v=start[i]+p
                u=start[i+1]+q
                if i%2: out[v].append(u)
                else: out[u].append(v)
    return out
head=[[0,1],[1,2,3],[3,4],[4,5,6],[6,7,8]]
first=head+[[7,9],[8,10]]
second=head+[[8],[8]]
assert cases==[(1,0),(1,1)]
assert [neighbors(G) for G in graphs]==[first,second]

def gram(rows,n):
    return [[sum(i in S and j in S for S in rows)
             for j in range(n)] for i in range(n)]

def dot(v,w): return sum(x*y for x,y in zip(v,w))
def eigen(L,t,v):
    assert len(L)==len(v)
    assert all(dot(row,v)==t*x for row,x in zip(L,v))
L=gram(first,11)
R=gram(second,9)
eigen(L,2,[0,0,0,0,0,0,0,-1,1,-1,1])
eigen(R,1,[1,0,-1,0,1,0,-1,-1,1])
eigen(R,3,[1,2,1,0,-3,-2,-1,1,3])
eigen(R,4,[1,3,2,3,1,0,-1,-1,-2])

# The difference vectors at the two terminal arms distinguish these
# cases.  For the first graph we show that 2 is a simple eigenvalue by
# displaying seven distinct nonzero eigenvalues (rank at most seven).
eigen(L,1,[1,0,-1,0,1,0,-1,0,0,1,1])
eigen(L,3,[1,2,1,0,-3,-2,-1,2,2,1,1])
eigen(L,4,[-2,-6,-4,-6,-2,0,2,3,3,1,1])
s=a*a-4*a+3
v=[K(1),a-1,a-2,s,s+a-1,2*a-3,(a-1)*(a-1)]
V=v+[s+a-1,s+a-1,a-2,a-2]
W=v+[s+1,(a-1)*(a-1)-1]
eigen(L,a,V)
eigen(R,a,W)
f=dot(W,W)
print('global FP dimension in basis 1, a, a^2', f)
assert f==K(70,-125,50) and norm(f)==K(5**3*13**2)
print('All checks passed.')
