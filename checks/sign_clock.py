"""Reproducible sign measurements from a binary record and finite checks.

encode reads the input word, keeping one comparison bit per grid point.
decode uses only these bits. No arithmetic data are needed by either.
"""
from fractions import Fraction as Q
from math import gcd,asin,sin,pi
from itertools import product
from collections import Counter
import json


def locations(n,k):
    L=n//5
    assert L>=1 and k>=1
    # Compute floor(L^((2*j+1)/(2*k))) exactly.
    for j in range(k):
        a,b=1,L+1
        z=L**(2*j+1)
        while b-a>1:
            m=(a+b)//2
            if m**(2*k)<=z:a=m
            else:b=m
        yield 2*L+(L*(2*j+1))//(2*k),a,L


def prefix(word):
    c=[0]
    for v in word:c.append(c[-1]+int(v))
    return c


def diff(c,x,h):
    return c[x+h]-2*c[x]+c[x-h]


def encode(word,k):
    c=prefix(word)
    return [int((diff(c,x,h)>=0)==(diff(c,x,L)>=0))
            for x,h,L in locations(len(word),k)]


def pool(bits):
    stack=[]
    for bit in bits:
        stack.append((int(bit),1))
        while len(stack)>1:
            a,b=stack[-2]
            c,d=stack[-1]
            if a*d<=c*b:break
            stack[-2:]=[(a+c,b+d)]
    return [Q(a,b) for a,b in stack for _ in range(b)]


def decode(bits):
    """Normalized lower-half estimates at grid midpoints, in increasing order."""
    top=.5+asin(2/3)/pi
    return [min(1.0,(1.5*sin(pi*(min(top,max(.5,float(q)))-.5)))**2)
            for q in pool(bits)]


def literal(bits):
    c=prefix(bits)
    def average(a,b):return Q(c[b+1]-c[a],b+1-a)
    return [max(min(average(a,b) for b in range(j,len(bits))) for a in range(j+1))
            for j in range(len(bits))]


def count(m,x,h):
    return sum(gcd(i,m)==1 for i in range(x,x+h))


def variance(m,h):
    data=[count(m,u,h) for u in range(m)]
    return Q(m*sum(v*v for v in data)-sum(data)**2,m*m)


def check_m(m):
    n,k=65,7
    poses=list(locations(n,k))
    pairs=[(x,h,L) for x,h,L in poses]
    vectors=[[] for _ in range(2*k)]
    ties=0
    for u in range(m):
        word=[int(gcd(i,m)==1) for i in range(u,u+n)]
        c=prefix(word)
        bits=encode(word,k)
        for j,(x,h,L) in enumerate(pairs):
            def raw(r):return count(m,u+x,r)-count(m,u+x-r,r)
            a,b=raw(h),raw(L)
            assert a==diff(c,x,h) and b==diff(c,x,L)
            assert bits[j]==int((a>=0)==(b>=0))
            ties+=int(a*b==0)
            vectors[2*j].append(a)
            vectors[2*j+1].append(b)
    v={i:variance(m,i) for i in range(n+1)}
    rows=[[(x-r,1),(x,-2),(x+r,1)] for x,h,L in poses for r in (h,L)]
    entries=0
    for i,ri in enumerate(rows):
        assert sum(vectors[i])==0
        for j,rj in enumerate(rows[:i+1]):
            actual=Q(sum(a*b for a,b in zip(vectors[i],vectors[j])),m)
            expected=-sum(s*t*v[abs(x-y)] for x,s in ri for y,t in rj)/2
            assert expected==actual
            entries+=1
    return ties,entries


def law(m,n):
    return Counter(tuple(int(gcd(t,m)==1) for t in range(u,u+n)) for u in range(m))


def tv(m,r,n):
    a,b=law(m,n),law(r,n)
    return sum(abs(Q(a[x],m)-Q(b[x],r)) for x in set(a)|set(b))/2


def quarter(m):
    ds=[i for i in range(1,m+1) if m%i==0]
    return Q(sum(i**4<=m for i in ds),len(ds))


if __name__=='__main__':
    assert __debug__
    trials=0
    for k in range(1,10):
        for bits in product(range(2),repeat=k):
            assert pool(bits)==literal(bits)
            ans=decode(bits)
            assert ans==sorted(ans) and 0<=ans[0]<=ans[-1]<=1
            trials+=1
    ties,entries=map(sum,zip(*(check_m(m) for m in range(2,101))))
    n,r=8,2
    m1,m2=r*1021,r*31*37
    assert (quarter(m1),quarter(m2))==(Q(1,2),Q(1,4))
    assert tv(m1,r,n)<=Q(n,1021)
    assert tv(m2,r,n)<=Q(n,31)+Q(n,37)
    assert tv(m1,m2,n)<=tv(m1,r,n)+tv(m2,r,n)
    print(json.dumps(dict(binary_lists=trials,moduli=99,starts=sum(range(2,101)),
        comparisons=7*sum(range(2,101)),ties=ties,covariance_entries=entries,
        example=dict(n=n,moduli=[m1,m2],quarter_masses=['1/2','1/4'],
                     tv=str(tv(m1,m2,n)))),indent=2))

