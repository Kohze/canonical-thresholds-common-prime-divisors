"""Critical exponent one on cubes.

For n=3, let d=gcd(x,y,z), reveal d^2 and the input mod d^2.
Use Mobius inversion on the primitive quotients rather than scanning X^3.
Python 3.10+ and NumPy. Quick check: --max-power 8.
"""
import argparse
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, log
from itertools import product
import json
import numpy as np


def ceil_ratio(x,y):
    return -(-x//y)


@lru_cache(None)
def primitive(n):
    return n**3-sum(primitive(n//j) for j in range(2,n+1))


def sieve(n):
    mu = [1]*(n+1)
    factors = [[] for _ in range(n+1)]
    for p in range(2,n+1):
        if not factors[p]:
            for m in range(p,n+1,p):
                mu[m] *= -1
                factors[m].append(p)
            for m in range(p*p,n+1,p*p):
                mu[m] = 0
    return mu,factors


def histogram(d,U,mu):
    if d>=U:
        return {1:primitive(U)}
    if d==1:
        return {primitive(U):1}
    counts = np.zeros((d,d,d),dtype=np.int64)
    residues = np.arange(1,d+1)
    for m in range(1,U+1):
        if not mu[m] or gcd(m,d)>1:
            continue
        top = U//m
        if top>=d:
            a,r = divmod(top,d)
            v = np.full(d,a,dtype=np.int64)
            v[(m*residues[:r])%d] += 1
            counts += mu[m]*np.multiply.outer(np.outer(v,v),v)
        else:
            ids = m*residues[:top]%d
            counts[np.ix_(ids,ids,ids)] += mu[m]
    # The inversion above removed divisors prime to d. Remove the rest.
    g = np.gcd(np.arange(d),d)
    bad = np.gcd.outer(np.gcd.outer(g,g),g)>1
    counts[bad] = 0
    assert counts.min()>=0 and counts.sum()==primitive(U)
    v,n = np.unique(counts,return_counts=True)
    return {int(a):int(b) for a,b in zip(v,n) if a}


def direct(X):
    c = Counter()
    for x,y,z in product(range(1,X+1),repeat=3):
        d = gcd(x,y,z)
        q = d*d
        c[d,x%q,y%q,z%q] += 1
    return Counter((d,v) for (d,*_),v in c.items())


S = 10**32


def zeta_interval():
    T = 10**6
    L = sum(S//m**3 for m in range(1,T+1))
    return L,L+T+ceil_ratio(S,2*T**2)


def distance(X,mu,fac,zeta):
    lo = hi = total = atoms = 0
    zl,zu = zeta
    for d in range(1,X+1):
        hist = histogram(d,X//d,mu)
        a,b = S**2,d**6
        for p in fac[d]:
            a *= p**3
            b *= p**3-1
        l,h = a//(zu*b),ceil_ratio(a,zl*b)
        for k,r in hist.items():
            total+=k*r
            atoms+=r
            lo+=r*min(l,k*S//X**3)
            hi+=r*min(h,ceil_ratio(k*S,X**3))
    assert total==X**3 and 0<lo<=hi<S
    approx = X*(2*S-hi-lo)/(2*S)
    return dict(X=X,atoms=atoms,lower=(S-hi)//10**20,upper=ceil_ratio(S-lo,10**20),
                scaled=round(approx,7),normalized=round(approx/log(X),7))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-power",type=int,default=15,choices=range(5,16))
    opts = parser.parse_args()
    mu,fac = sieve(max(45,2**opts.max_power))
    for X in range(1,46):
        hist = Counter()
        for d in range(1,X+1):
            for k,n in histogram(d,X//d,mu).items():
                hist[d,k]=n
        assert hist==direct(X)
    zeta = zeta_interval()
    runs = [distance(2**j,mu,fac,zeta) for j in range(5,opts.max_power+1)]
    print(json.dumps(dict(direct_censuses=45,denominator=10**12,runs=runs),indent=2))


if __name__=="__main__":
    main()
