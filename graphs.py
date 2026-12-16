"""All simple anchored graphs on six vertices; integral Walsh state vectors.
Also a chorded-cycle negative control on eight vertices.
"""
from itertools import combinations, permutations
import numpy as np

assert __debug__
def fwht(x):
    y=x.copy()
    b=1
    while b<y.shape[1]:
        p=y.reshape(len(x),-1,2,b)
        a,c=p[:,:,0,:].copy(),p[:,:,1,:].copy()
        p[:,:,0,:]=a+c
        p[:,:,1,:]=a-c
        b*=2
    return y

def verify(n,edges,all_graphs):
    d=2**n
    masks=[(1<<i if i>=0 else 0)^(1<<j) for i,j in edges]
    parity=np.array([[(g&x).bit_count()%2 for x in range(d)] for g in masks],dtype=np.int64)
    # Real part of twice an eighth root in Z[sqrt(2)].
    re=np.array([(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)],dtype=np.int64)
    if all_graphs:
        girths=np.full(1<<len(edges),100)
        edgebit={e:1<<j for j,e in enumerate(edges)}
        ids=np.arange(len(girths))
        for size in (6,4):
            for vs in combinations(range(-1,n),size):
                for order in permutations(vs[1:]):
                    if order[0]>order[-1]:continue
                    p=(vs[0],)+order
                    cycle=sum(edgebit[tuple(sorted((p[j-1],p[j])))] for j in range(size))
                    girths[(ids&cycle)==cycle]=size
        assert sum(g==6 and i.bit_count()==6 for i,g in enumerate(girths))==60
    else:
        ids=np.array([(1<<len(edges))-1])
        girths=np.array([4])
    maximum={}
    hist={}
    for start in range(0,len(ids),512):
        z=ids[start:start+512]
        coeff=(z[:,None]>>np.arange(len(edges)))&1
        k=coeff@parity
        # Vary signs on selected edges across assignments.
        signs=np.where((z[:,None]+np.arange(len(edges)))%3==1,-1,1) if all_graphs else 1
        t=(coeff*signs)@parity
        a,b,c,e=[fwht(re[(t+j)%8,l]) for j in (0,2) for l in (0,1)]
        A=fwht(a*a+2*b*b+c*c+2*e*e)
        B=fwht(2*(a*b+c*e))
        den=4*d*d
        assert np.all(A[:,0]==den) and not B[:,0].any()
        # Independent sampler: cos(2 theta)=1/sqrt(2) at both signs.
        scale=1<<max((len(edges)+1)//2,2*n+2)
        part=scale>>((k+1)//2)
        A=A*(scale//den)-part*(1-k%2)
        B=B*(scale//den)-part*(k%2)
        assert not (A*B).any()
        peak=(A*A+2*B*B).max(axis=1)
        for g,x in zip(girths[start:start+512],peak):
            g,x=int(g),int(x)
            assert x*(1<<g)<=9*scale**2
            if g==100:assert x==0
            hist[g]=hist.get(g,0)+1
            maximum[g]=max(maximum.get(g,0),x)
    print("girth (100=none), graphs, peak squared numerator /",scale**2,
          sorted((g,hist[g],maximum[g]) for g in hist))
    if all_graphs:
        assert maximum[6]*64==scale**2
    else:
        assert maximum[4]*256>9*scale**2
        print("replacing shortest cycle by a chorded 8-cycle fails: PASS")

verify(5,list(combinations(range(-1,5),2)),True)
verify(8,[(i,j) for i in range(4) for j in range(4,8)],False)
print("graph bound: PASS")
