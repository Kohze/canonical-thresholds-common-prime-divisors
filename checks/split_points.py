"""Finite-box distances for gcd(x*x-D,y)^2, D=1,2.

The printed interval endpoints use directed integer rounding, including
an elementary bound on the uncomputed prime tail. The displayed scaled
midpoints are floating-point diagnostics only.

Python 3.10+ and NumPy. Quick run: python split_points.py --max-power 8
"""
from collections import Counter
import argparse
import json
from math import gcd, isqrt, log, sqrt
import numpy as np

UNIT = 10**26


def ceil_ratio(x, y):
    return -(-x//y)


def primes(n):
    odd = bytearray(b'\1')*(n+1)
    odd[0:2] = b'\0\0'
    for k in range(2, isqrt(n)+1):
        if odd[k]:
            odd[k*k::k] = b'\0'*((n-k*k)//k+1)
    return [k for k in range(2,n+1) if odd[k]]


def roots(D, p):
    if p == 2:
        return 1
    return 2 if D == 1 or p%8 in (1,7) else 0


def blank_interval(D, P, ps):
    lo = hi = UNIT
    for p in ps:
        num = p*p - roots(D,p)
        lo = lo*num//(p*p)
        hi = ceil_ratio(hi*num, p*p)
    # Product over the remaining primes is at least 1-2*sum_{n>P} n^-2.
    return lo*(P-2)//P, hi


def atom_interval(d, D, blank, ps):
    # At p|d, knowing the residue mod d*d decides the exact local gcd.
    lo, hi = blank
    a, b = 1, d**4
    n = d
    for p in ps:
        if p*p > n:
            break
        if n%p == 0:
            assert roots(D,p)
            a *= p*p
            b *= p*p-roots(D,p)
            while n%p == 0:
                n //= p
    if n > 1:
        assert roots(D,n)
        a *= n*n
        b *= n*n-roots(D,n)
    return (lo*a//b, ceil_ratio(hi*a,b))


def counts_direct(X, D):
    mass = Counter()
    for x in range(1, X+1):
        for y in range(1, X+1):
            d = gcd(x*x-D, y)
            mass[d,x%(d*d),y%(d*d)] += 1
    return Counter((d,v) for (d,_,_),v in mass.items())


def counts(X,D):
    # Histogram of (gcd before squaring, number of points at this residue).
    # If d*d > X, a positive count must be one.
    cut = isqrt(X)
    assert 1 <= X <= 2**15
    parts = []
    singles = np.zeros(X+1, dtype=np.int64)
    ones = 0
    y = np.arange(1,X+1,dtype=np.int64)[None,:]
    for i in range(1,X+1,192):
        x = np.arange(i,min(X+1,i+192),dtype=np.int64)[:,None]
        d = np.gcd(x*x-D,y)
        ones += int(np.count_nonzero(d==1))
        singles += np.bincount(d[d>cut],minlength=X+1)
        ix, iy = np.nonzero((d>1) & (d<=cut))
        g = d[ix,iy]
        r = (x[ix,0]%(g*g))*X+y[0,iy]%(g*g)
        u,c = np.unique(g*(X*X)+r,return_counts=True)
        parts.append((u,c))
    out = Counter()
    if ones:
        out[1,ones] += 1
    for d, n in enumerate(singles):
        if n:
            out[d,1] += int(n)
    keys = np.concatenate([u for u,_ in parts])
    vals = np.concatenate([c for _,c in parts])
    if len(keys):
        order = np.argsort(keys)
        keys = keys[order]
        starts = np.r_[0,np.flatnonzero(np.diff(keys))+1]
        sizes = np.add.reduceat(vals[order],starts)
        out.update((int(k),int(v)) for k,v in zip(keys[starts]//(X*X),sizes))
    assert sum(v*t for (_,v),t in out.items()) == X*X
    return out


def evaluate(X,D,blank,ps):
    hist = counts(X,D)
    low = high = 0
    for (d,k),num in hist.items():
        a,b = atom_interval(d,D,blank,ps)
        low += num*min(k*UNIT//(X*X), a)
        high += num*min(ceil_ratio(k*UNIT,X*X), b)
    lo,hi = UNIT-high,UNIT-low
    assert 0 < lo <= hi < UNIT
    norm = sqrt(X)/(log(X) if D==1 else 1)
    return dict(X=X, D=D, lower=lo//10**16, upper=ceil_ratio(hi,10**16),
                normalized_midpoint=round(norm*(lo+hi)/(2*UNIT),6))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--max-power',type=int,default=15,choices=range(5,16))
    opts = parser.parse_args()
    tests = 0
    for D in (1,2):
        for n in list(range(2,72))+[191,192,193,245]:
            assert counts(n,D) == counts_direct(n,D)
            tests += 1
    P = 1000000
    ps = primes(P)
    assert len(ps)==78498
    blank = {D:blank_interval(D,P,ps) for D in (1,2)}
    for p in ps[:80]:
        for D in (1,2):
            assert roots(D,p)==sum((x*x-D)%p==0 for x in range(p))
    runs = [evaluate(2**j,D,blank[D],ps) for j in range(5,opts.max_power+1) for D in (1,2)]
    print(json.dumps(dict(bound_denominator=10**10,prime_cutoff=P,
                          direct_censuses=tests,local_root_checks=160,runs=runs),indent=2))


if __name__ == '__main__':
    main()

