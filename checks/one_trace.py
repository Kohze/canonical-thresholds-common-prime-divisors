"""Exact regression checks on all cyclic starts, including singular fits."""
from math import gcd
from fractions import Fraction as Q
import json


def fit(xs,ys):
    n=len(xs)
    x=sum(xs)
    xx=sum(i*i for i in xs)
    y=sum(ys)
    xy=sum(i*j for i,j in zip(xs,ys))
    d=n*xx-x*x
    assert d>0
    a,b=xx*y-x*xy,n*xy-x*y
    residual=[d*j-a-b*i for i,j in zip(xs,ys)]
    assert sum(residual)==sum(i*r for i,r in zip(xs,residual))==0
    rss=sum(r*r for r in residual)
    assert rss==d*(d*sum(j*j for j in ys)-a*y-b*xy)
    return Q(a,d),Q(b,d),Q(rss,n*d*d),residual


def test(m,times):
    last=times[-1]
    word=[int(gcd(i,m)==1) for i in range(m)]
    counts=[0]
    for i in range(m+last):
        counts.append(counts[-1]+word[i%m])
    pi=Q(sum(word),m)
    aa=bb=total=intercept=slope=err=Q(0)
    zero=0
    for u in range(m):
        ys=[counts[u+h]-counts[u] for h in times]
        a,b,v,r=fit(times,ys)
        ap,bp,vp,rp=fit(times,[5+7*h+y for h,y in zip(times,ys)])
        assert (ap,bp,vp,rp)==(a+5,b+7,v,r)
        aa+=a
        bb+=b
        total+=Q(sum((m*y-sum(word)*h)**2 for h,y in zip(times,ys)),m*m*len(times))
        intercept+=(a+(b-pi)*Q(sum(times),len(times)))**2
        slope+=(b-pi)**2
        err+=v
        zero+=int(v==0)
    assert aa==0 and bb==sum(word)
    varx=Q(sum(x*x for x in times),len(times))-Q(sum(times),len(times))**2
    assert total==intercept+varx*slope+err
    return zero


if __name__=='__main__':
    assert __debug__
    runs=[]
    for times in (list(range(1,12)),[1,2,7,9,16,24,37],list(range(1,65))):
        z=sum(test(m,times) for m in range(2,121))
        runs.append(dict(length=times[-1],prefixes=len(times),fits=sum(range(2,121)),zero_variance=z))
    # Three distinct primes force an all-zero word of length three.
    assert all(gcd(20+j,30)>1 for j in range(3))
    # A full period has constant final count but internal fluctuations.
    assert fit(list(range(1,7)),[0,1,1,1,1,2])[2]>0
    print(json.dumps(dict(runs=runs),indent=2))

