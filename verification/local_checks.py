"""Rational bounds for the five local graph calculations."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
if not __debug__:
    raise SystemExit("Assertions must be enabled.")

def evaluate(coeff, x):
    val = 0
    for c in reversed(coeff):
        val = val*x+c
    return val


def sqrt_bound(x, high=False):
    x = F(x)
    d = 10**25
    k = isqrt(x.numerator*d*d//x.denominator)
    return F(k + int(high), d)


class I:
    """Closed rational intervals, with strict comparisons only."""
    def __init__(self, a, b=None):
        self.lo, self.hi = F(a), F(a if b is None else b)
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        other = interval(other)
        return I(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        other = interval(other)
        products = [a*b for a in (self.lo, self.hi)
                    for b in (other.lo, other.hi)]
        return I(min(products), max(products))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo*self.hi > 0
        return I(1/self.hi, 1/self.lo)

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def __rtruediv__(self, other):
        return other * self.reciprocal()

    def __lt__(self, other):
        return self.hi < interval(other).lo

    def __gt__(self, other):
        return self.lo > interval(other).hi

    def sqrt(self):
        return I(sqrt_bound(self.lo), sqrt_bound(self.hi, True))


def interval(x):
    return x if isinstance(x, I) else I(x)


def cycle(L,p,length,leaf=None):
    # Eliminate the extra leaf first and then the tridiagonal path
    # on length-1 vertices. All pivots are strictly positive.
    a = [L-p[1] if i == leaf else L for i in range(1,length)]
    b = [I(1)] + [I(0)]*(length-3) + [I(1)]
    for j in range(1,len(a)):
        assert a[j-1] > 0
        a[j] = a[j]-1/a[j-1]
        b[j] = b[j]+b[j-1]/a[j-1]
    assert a[-1] > 0
    for j in reversed(range(len(a))):
        b[j] = (b[j]+(b[j+1] if j+1<len(a) else 0))/a[j]
    return p[3]+b[0]+b[-1]


polys = {
    '10': (11,-7,1),
    'alpha': (-5,12,-7,1),
    '11': (-89,210,-183,74,-14,1),
    '13': (233,-654,717,-394,115,-17,1)
}
brackets = {
    '10': ('2.1489611','2.1489612'),
    'alpha': ('2.15663937','2.15663939'),
    '11': ('2.1639101','2.1639102'),
    '13': ('2.18424175','2.18424176')
}

polys['14']=(-29,31,-10,1)
brackets['14']=('2.1913324110','2.1913324111')

def local(n):
    L=I(*brackets[n])
    q=L*L
    assert evaluate(polys[n],q.lo)<0<evaluate(polys[n],q.hi)
    def g(x):
        assert L>x
        return 1/(L-x)
    def gg(x):return g(g(x))
    p=[I(0)]
    for i in range(5):p.append(g(p[-1]))
    _,p1,p2,p3,p4,p5=p
    b1=g(2*p1)
    b2=g(b1)
    r=(L-(q-4).sqrt())/2
    assert p5<r and r<b2 and b2<b1 and b1<2*p1
    assert p4+2*L/(q-2)>L
    assert (p3+2*L/(q-2)<L) if n=='14' else (p3+2*L/(q-2)>L)
    assert all(cycle(L,p,4,i)>L for i in (1,2))
    assert all(cycle(L,p,6,i)>L for i in (1,2,3))
    assert p3+p1+2*p2>L and p2+p1+g(3*p1)>L and 2*r+2*p1>L
    assert g(p3+p1)+2*b2>L
    T=L-g(p3+p1)
    a=gg(p1+p2)
    assert T<2*r and T<p2+b1 and T<p3+b2 and T<p2+a and T<p2+gg(3*p1)
    assert T-p1<g(p1+p2) and T-p1<gg(3*p1)
    assert T-p1<gg(p1+b1) and T-p1<gg(p1+a)
    assert 2*p3+g(3*p1)>L and 2*p3+g(2*p2)>L
    assert 2*p3+g(p1+b1)>L and p3+g(p1+p2)+b2>L
    assert 2*p3+gg(3*p1)>L
    assert p1*(L*(L-p3-a)-1)<p2*(L*a-1)
    c=gg(2*p2)
    assert p2*(L*c-1)>(q-2)*(L-p3-c)-L+p1
    assert p3+2*gg(p1+r)>L
    def v(H):return p1+gg(p1+H)/(q-1)
    def R(H):return L-gg(p1+H)-v(H)
    assert R(b1)<p4
    assert 3*p1>2*p2 and R(gg(2*p2))<p3
    assert R(gg(p1+p3))<p5
    assert (p4<R(gg(p1+p3))) if n=='14' else (p4>R(gg(p1+p3)))
    assert R(gg(p1+p4))<p4
    assert gg(gg(p1+r))<v(a)<gg(gg(p1+b2))
    print(n,'verified local comparisons')

def initial14():
    f=polys['14']
    L=I(*brackets['14'])
    q=L*L
    Q=[q,I('3.44504','3.44505'),I('1.75302','1.75303')]
    assert all(evaluate(f,x.lo)*evaluate(f,x.hi)<0 for x in Q)
    V=[[I(1),x-3,(x-3)*(x-3)-2] for x in Q]
    B=[(q-2)/2*(q/x).sqrt() for x in Q]
    def cofactor(i,j):
        a,b=[s for s in range(3) if s!=i]
        c,d=[s for s in range(3) if s!=j]
        return (-1)**(i+j)*(V[a][c]*V[b][d]-V[a][d]*V[b][c])
    def sup(x):return max(abs(x.lo),abs(x.hi))
    assert all(sum(sup(cofactor(i,j))*B[i] for i in range(3)) <14 for j in range(3))
    E=[]
    for c in product(range(-1,2),repeat=3):
        e=[sum(a*b for a,b in zip(c,row)) for row in V]
        if e[0]<1 or e[0]>(q-2)/2:continue
        if any(x*y*y>q*e[0]*e[0] for x,y in zip(Q,e)):continue
        E.append(c)
    print('Initial path at 14:',E)
    assert E==[(1,0,0)]
    assert evaluate(f,1)==-7

def residues14():
    candidates=[(-13,19,-8,1),(3,-5,1),(7,-6,1),(-5,17,-8,1),
                (-17,24,-9,1),(2,-5,1),polys['10'],polys['alpha'],
                polys['11'],(6,-6,1),polys['13'],(1,-5,1)]
    f=polys['14']
    assert all(evaluate(h,z)%29 for h in candidates for z in [7,25])
    assert all(evaluate(f,z)%29==0 for z in [0,14,25]) and evaluate(f,7)%29
    C=[2,23]
    for i in range(2,6):C.append((23*C[-1]-C[-2])%29)
    assert C.index(2,1)==5 and C[2]+2==7
    print('Residue test at 14 verified')

if __name__=='__main__':
    for name in polys:local(name)
    initial14()
    residues14()
