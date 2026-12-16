"""Direct state vectors, n=3: enumerate all 8^4 ordered pi/8 mask lists.
Real algebraic numbers are pairs (a,b) for a+b*sqrt(2).
"""
from itertools import product
from math import comb
from fractions import Fraction as F

assert __debug__
n=3
m=4
D=2**n
def parity(x):
    return x.bit_count()&1

# Twice the real part of exp(-i*pi*j/4) in the pair convention.
re=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
def weights(cols):
    return [sum(parity(g&x) for g in cols) for x in range(D)]

def direct(cols):
    w=weights(cols)
    p=[]
    for y in range(D):
        a,b,c,d=0,0,0,0
        for x,k in enumerate(w):
            u=(-1)**parity(y&x)
            i,j=re[k%8]
            l,r=re[(k+2)%8]
            a+=u*i;b+=u*j;c+=u*l;d+=u*r
        p.append((a*a+2*b*b+c*c+2*d*d,2*a*b+2*c*d))
    return [(F(sum((-1)**parity(y&s)*p[y][0] for y in range(D)),4*D*D),
             F(sum((-1)**parity(y&s)*p[y][1] for y in range(D)),4*D*D)) for s in range(D)]

def incoherent(k):
    return (0,F(1,2**((k+1)//2))) if k%2 else (F(1,2**(k//2)),0)

def multiply(x,y):
    a,b=x;c,d=y
    return a*c+2*b*d,a*d+b*c

for base in [(),(1,2,3,4,4,7)]:
    mu=direct(base)
    changes=ties=fail=full=0
    first=second=0
    error=F(0)
    for cols in product(range(D),repeat=m):
        actual=direct(base+cols)
        assert actual[0]==(1,0)
        w=weights(cols)
        if min(w[1:])>0:full+=1
        cnt=sum(k<2 for k in w[1:])
        first+=cnt
        second+=cnt*(cnt-1)
        e=0
        peak=0
        for i in range(1,D):
            x,y=actual[i]
            a,b=multiply(mu[i],incoherent(w[i]))
            # For pi/8 all terms in a fixed parity are in one coordinate.
            assert (x-a)*(y-b)==0 and x*y==0
            e=max(e,((x-a)**2+2*(y-b)**2)**2)
            peak=max(peak,x*x+2*y*y)
        error+=e
        changes+=e!=0
        if not base and not e:
            assert peak==F(1,2**min(w[1:]))
            assert (peak>F(1,4))==(cnt>0)
        ties+=peak==F(1,4)
        fail+=peak>F(1,4)
    prob=F(sum(comb(m,t) for t in range(2)),2**m)
    assert first==D**m*(D-1)*prob and second==D**m*(D-1)*(D-2)*prob**2
    assert error>0 and changes and fail
    print("base",base,"full rank",full,"changed",changes,"mean max error^4",error/D**m,
          "uniform at K=2: ties",ties,"failures",fail)
print("direct Walsh and rare-event counts: PASS")
