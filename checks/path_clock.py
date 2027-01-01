"""Finite implementation of empirical Brownian time normalization.

From a binary word of length 2n return integer-width knots.
Between consecutive knots the path is linear in the returned time.
This reference implementation uses exact rational second moments.
"""
from fractions import Fraction as Q
from math import gcd,log
import json


def prefix(w):
    out=[0]
    for v in w:out.append(out[-1]+v)
    return out


def fit(c,n):
    t=n*(n+1)//2
    tt=n*(n+1)*(2*n+1)//6
    y=sum(c[1:n+1])
    ty=sum(i*c[i] for i in range(1,n+1))
    p=Q(n*ty-t*y,n*tt-t*t)
    a=Q(y-p*t,n)
    r=[c[i]-a-i*p for i in range(1,n+1)]
    assert sum(r)==sum(i*z for i,z in enumerate(r,1))==0
    return p,sum(z*z for z in r)/n


def knots(w,check=False):
    assert len(w)%2==0 and len(w)>=4
    n=len(w)//2
    c=prefix(w)
    p,v=fit(c,n)
    if not v:return None
    d=prefix(c)
    rows=[]
    moments=[]
    for h in range(1,n+1):
        a=[]
        for i in range(n):
            value=Q(h-1,2)*p+c[i]-Q(d[i+h]-d[i],h)
            if check:
                assert value==sum(p*j-(c[i+j]-c[i]) for j in range(h))/h
            a.append(value)
        rows.append(a)
        moments.append(sum(z*z for z in a)/(n*v))
    assert moments[0]==0
    maximum=Q(0)
    times=[]
    for h,z in enumerate(moments,1):
        maximum=max(maximum,z)
        times.append(float(maximum)+log(h)/(log(n)**2))
    times=[x/times[-1] for x in times]
    assert times[0]==0 and times[-1]==1 and all(x<y for x,y in zip(times,times[1:]))
    return times,rows,v,moments


def sample(w):
    result=knots(w)
    if result is None:return [0.,1.],[[0.,0.] for _ in range(len(w)//2)]
    times,rows,v,_=result
    paths=[[float(x)/float(v)**.5 for x in path] for path in zip(*rows)]
    return times,paths


if __name__=='__main__':
    assert __debug__
    runs=[]
    for n in (4,7,12):
        zeros=falls=entries=starts=0
        for m in range(2,26):
            for u in range(m):
                w=[int(gcd(i,m)==1) for i in range(u,u+2*n)]
                z=knots(w,True)
                starts+=1
                if z is None:
                    zeros+=1
                    continue
                times,rows,v,moments=z
                # Complementing the input reverses every contrast.
                t2,r2,v2,q2=knots([1-a for a in w])
                assert t2==times and v2==v and moments==q2
                assert all(x==-y for a,b in zip(rows,r2) for x,y in zip(a,b))
                falls+=int(any(y<x for x,y in zip(moments,moments[1:])))
                entries+=n*n
        runs.append(dict(n=n,words=starts,zero_fit=zeros,nonmonotone_moments=falls,
                         checked_contrasts=entries))
    print(json.dumps(dict(runs=runs),indent=2))

