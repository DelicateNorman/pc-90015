"""Conditional fourth moment on a three-dimensional complement.
Exactly enumerate all uniform restricted masks for a pi/8 layer.
We scale the centered phase by sqrt(2)^k to stay in Gaussian integers.
"""
from itertools import product, combinations
from collections import Counter
from math import prod

assert __debug__
def rank(row):
    span={0}
    for i in row:span.update([x^i for x in span])
    return len(span).bit_length()-1

# Use the non-conjugated fourth power throughout, hence fully symmetric.
types=Counter(tuple(sorted(row)) for row in product(range(8),repeat=4))
kind={row:rank(row) for row in types}
circuits=[r for r in types if kind[r]==3 and 0 not in r and len(set(r))==4
          and r[0]^r[1]^r[2]^r[3]==0]
assert len(circuits)==7
m3=[r for r in types if kind[r]>=3]
for k in [1,2,3]:
    sums=Counter()
    total=complex_real=0
    for cols in product(range(8),repeat=k):
        z=[]
        for x in range(8):
            a,b=1,0
            for u in cols:
                sign=(-1)**((x&u).bit_count())
                a,b=a-sign*b,b+sign*a
            z.append((a-1,b))
        total+=sum(a for a,b in z)**4
        a=sum(a for a,b in z)
        b=sum(b for a,b in z)
        complex_real+=a**4-6*a*a*b*b+b**4
        for row in m3:
            a,b=1,0
            for x in row:
                c,d=z[x]
                a,b=a*c-b*d,a*d+b*c
            sums[row]+=a
    assert all(sums[r]==(8**k*(2**k-1) if r in circuits else 0) for r in m3)
    signal=sum(types[row]*sums[row] for row in m3)
    assert signal>0
    print("active",k,"scaled real fourth sum",total,"Re complex fourth sum",complex_real,
          "rank-three contribution",signal)
    # Four independent points in the next dimension.
    g4=0
    for cols in product(range(16),repeat=k):
        p=prod(prod(1+1j*(-1)**((u>>j)&1) for u in cols)-1 for j in range(4))
        # All Gaussian integers here are exactly representable.
        g4+=p
    assert g4==0
print("conditional high-rank cancellations: PASS")
