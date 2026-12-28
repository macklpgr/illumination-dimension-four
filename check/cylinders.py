"""Exact certificate checks for the parameter partition and contact geometry.
Run this file and the C++ checker against the same cylinders.txt.
No external dependencies.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from collections import Counter
from pathlib import Path

D = 10000
M = 10**15
def low(q):
    return F(isqrt((q.numerator * M*M) // q.denominator), M)
def high(q):
    return low(q) + F(1,M)
def require(ok):
    if not ok:
        raise ValueError('certificate check failed')
def contacts(n,ind,rows):
    l=[F(1)]+[F(i,n) for i in ind]
    h=[F(1)]+[F(i+1,n) for i in ind]
    c=[(x+y)/2 for x,y in zip(l,h)]
    A2=sum(x*x for x in l)
    S2=sum(x*x for x in c)
    sl,su=low(S2),high(S2)
    tang=1/(n*(low(A2)+low(A2-F(1,n*n))))
    for i,z in enumerate(rows):
        Q=sum(x*x for x in z)
        if 4*Q <= D*D:
            continue
        # Upper bound on sine of angle between aligned true and center strip normals
        alpha=h[i]/low(h[i]**2 + A2-l[i]**2)
        require(alpha<1)
        delta=(alpha+c[i]/sl)*tang/low(1-alpha**2)
        # Bound p, dot product of integer row z with the chosen center unit normal
        inner=sum(x*y for x,y in zip(z,c[1:]))
        if i==0:
            pl,pu=inner/high(S2-1),inner/low(S2-1)
        else:
            a=z[i-1]-inner*c[i]/(sl*(sl+1))
            b=z[i-1]-inner*c[i]/(su*(su+1))
            pl=min(a,b)/high(1-c[i]**2/S2)
            pu=max(a,b)/low(1-c[i]**2/S2)
        require(0<pl<=pu and pl*pl<=Q)
        require(pu*(1+F(1733,1000)*delta)+2*high(Q-pl*pl)<=D)

def verify(records):
    pending={(1,(0,0,0,0))}
    count=Counter()
    for line in records:
        n,*data=map(int,line.split())
        require(len(data)==56 and n in [8,16,32,64,128])
        ind=tuple(data[:4])
        require(all(0<=x<n for x in ind))
        require(tuple(sorted(ind,reverse=True)) == ind)
        rows=[data[4+4*j:8+4*j] for j in range(5)]
        contacts(n,ind,rows)
        # Any dyadic record must be a pending leaf, or descend from one.
        path=[(n,ind)]
        while path[-1] not in pending:
            m,idx=path[-1]
            require(m>1)
            path.append((m//2,tuple(i//2 for i in idx)))
        for m,idx in reversed(path[1:]):
            pending.remove((m,idx))
            for s in product(range(2),repeat=4):
                child=tuple(2*i+j for i,j in zip(idx,s))
                if all(i>=j for i,j in zip(child,child[1:])):
                    pending.add((2*m,child))
        pending.remove((n,ind))
        count[n]+=1
    require(not pending)
    print('Checked partition and contact enclosures',dict(count))
if __name__=='__main__':
    with Path(__file__).with_name('cylinders.txt').open() as records:
        verify(records)
