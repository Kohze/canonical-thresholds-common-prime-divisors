"""Exact discrete regression bounds and possible short records."""
from math import gcd,prod
from itertools import combinations
from fractions import Fraction as Q
import json


def step(n,j):
    # Project the list 1_{h>j}, 1 <= h <= n, on the intercept and h.
    y=n-j
    hy=(n*(n+1)-j*(j+1))//2
    h=n*(n+1)//2
    hh=n*(n+1)*(2*n+1)//6
    det=n*hh-h*h
    a,b=hh*y-h*hy,n*hy-h*y
    var=Q(y*det-a*y-b*hy,n*det)
    t=Q(j*(n-j),n*n)
    assert var==t-3*t*t*Q(n*n,n*n-1)
    assert var<Q(1,12)
    return var


def check(n,B,ps):
    assert all(p>n and gcd(B,p)==1 for p in ps)
    large=prod(ps)
    m=B*large
    patterns=0
    for u in range(B):
        base=[int(gcd(u+j,B)==1) for j in range(n)]
        where=[j for j in range(n) if base[j]]
        poss={tuple(j for j in where if gcd(v+j,large)>1)
              for v in range(u,m,B)}
        assert poss=={sub for i in range(len(ps)+1) for sub in combinations(where,i)}
        patterns+=len(poss)
    return dict(n=n,B=B,extra=list(ps),starts=m,patterns=patterns)


if __name__=='__main__':
    assert __debug__
    best=Q(0)
    count=0
    for n in range(2,201):
        for j in range(n+1):
            best=max(best,step(n,j))
            count+=1
    runs=[check(3,2,(5,7)),check(5,6,(7,11,13)),check(9,30,(11,13)),
          check(12,30,(13,17,19)),check(18,6,(19,23,29))]
    print(json.dumps(dict(steps=count,maximum=str(best),runs=runs),indent=2))

