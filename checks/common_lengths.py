"""Exact finite tests for common interval lengths.

For each m we compare direct counts to the Hausman--Shapiro sum and
the covariance identity. We check the positive matrix represented by
triangular kernels, and compare the asymptotic scale with finite data.
"""
from fractions import Fraction as Q
from math import gcd,prod
from statistics import median
import json


def primes(m):
    p=2
    while p*p<=m:
        if m%p==0:
            yield p
            while m%p==0:m//=p
        p+=1
    if m>1:yield m


def records(m):
    ps=list(primes(m))
    R=prod(ps)
    phi=prod(p-1 for p in ps)
    pi=Q(phi,R)
    weights={1:Q(1)}
    for p in ps:
        weights={**{d:Q(p-2,p)*x for d,x in weights.items()},
                 **{p*d:x for d,x in weights.items()}}
    assert sum(weights.values())==2**len(ps)*pi

    def var(h):
        return sum(w*Q((h%d)*(d-h%d),d*d) if h%d else Q(0)
                   for d,w in weights.items())

    def scaled(h):
        return sum(1 for d in weights if d<=h)*pi/6

    def triangle(h):
        return sum(min(Q(1),Q(h,d)) for d in weights)

    flags=[int(gcd(i,R)==1) for i in range(R)]
    def row(h):
        cycles,tail=divmod(h,R)
        number=cycles*phi+sum(flags[:tail])
        z=[]
        for i in range(R):
            z.append(R*number-phi*h)
            number+=flags[(i+tail)%R]-flags[i]
        assert sum(z)==0
        return z

    hs=(1,3,11,30,31,100,1000)
    rows=[row(h) for h in hs]
    comparison={}
    km=[]
    for i,h in enumerate(hs):
        v=var(h)
        comparison[h]=v/scaled(h)
        assert Q(sum(x*x for x in rows[i]),R**3)==v
        k=[]
        for j,l in enumerate(hs):
            if i<j:
                assert Q(sum(x*y for x,y in zip(rows[i],rows[j])),R**3)==(v+var(l)-var(l-h))/2
            k.append((triangle(h)+triangle(l)-triangle(abs(h-l)))/2)
        km.append(k)
    # Exact Schur complements for the unnormalized Gram matrix.
    # A zero diagonal of a positive semidefinite matrix forces a zero row.
    for i in range(len(hs)):
        d=km[i][i]
        assert d>=0
        if d==0:
            assert all(x==0 for x in km[i][i:])
        else:
            for j in range(i+1,len(hs)):
                for l in range(i+1,len(hs)):
                    km[j][l]-=km[j][i]*km[i][l]/d
    return comparison


if __name__=='__main__':
    assert __debug__
    runs=[records(m) for m in range(2,1001)]
    rows=[]
    for h in runs[0]:
        ratios=[r[h] for r in runs]
        rows.append(dict(H=h,zero=sum(v==0 for v in ratios),median=str(median(ratios)),
                         median_abs_error=str(median(abs(v-1) for v in ratios))))
    print(json.dumps(dict(moduli=len(runs),variances=7*len(runs),covariances=21*len(runs),
                          finite_ratios=rows),indent=2))

