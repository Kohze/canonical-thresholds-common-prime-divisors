"""Exact finite coefficient averages for the squared gcd of three affine forms."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, gcd, prod
import json


@lru_cache(None)
def kernel(x):
    # Average [3*v - j - x]_+ with j binomial(3,v) and v uniform.
    s = Q(0)
    for j in range(4):
        u = j+x
        t = min(Q(1), max(Q(0), u/3))
        for k in range(4-j):
            d = j+k+1
            s += comb(3,j)*comb(3-j,k)*(-1)**k*(
                3*(1-t**(d+1))/(d+1) - u*(1-t**d)/d)
    assert s >= 0
    return s


def brute(r, phi):
    # Uniform starting position and uniform length.
    counter = Counter()
    for a in range(r):
        total = 0
        for n in range(r):
            counter[total] += 1
            total += r*(gcd(a+n,r)==1)-phi
        assert total == 0
    return counter


@lru_cache(None)
def conditional(primes):
    r = prod(primes)
    phi = prod(p-1 for p in primes)
    # The discrepancy is a difference of two independent uniform
    # endpoint values, also after changing the length by one.
    hist = Counter()
    total = 0
    for b in range(r):
        hist[total] += 1
        total += r*(gcd(b,r)==1)-phi
    assert total == 0
    diff = Counter()
    for a, na in hist.items():
        for b, nb in hist.items():
            diff[b-a] += na*nb
    assert sum(diff.values()) == r*r
    # Conditional second moment for two independent endpoints
    # equals twice the variance in the random modulus theorem.
    two_var = Q(sum(d*d*c for d,c in diff.items()), r*r*phi*phi)
    assert two_var == (2**len(primes)*Q(r,phi)-1)/6
    if r <= 250:
        assert brute(r, phi) == diff
    val = sum(c*kernel(Q(d,phi)) for d,c in diff.items())/(r*r)
    return val


def unconditional(primes):
    s = mass = Q(0)
    delta = [Q(p-1,p*(p+2)) for p in primes]
    for mask in product((False,True),repeat=len(primes)):
        blank = tuple(p for p,m in zip(primes,mask) if m)
        pr = prod((d if m else 1-d) for d,m in zip(delta,mask))
        mass += pr
        s += pr*conditional(blank)
    assert mass == 1
    return s, prod(1+4*d for d in delta)


def check_balance():
    rows = []
    for p in (2,3,5,7):
        counts = []
        for shear in (False,True):
            v = [[0]*p for _ in range(4)]
            for x in product(range(p),repeat=4):
                if all((t - shear*x[3]) % p == 0 for t in x[:3]):
                    continue
                for a,t in zip(v,x):
                    a[t] += 1
            assert sum(v[0]) == p**4-p
            assert all(len(set(a))==1 for a in v) == shear
            counts.append(v)
        rows.append(dict(p=p,unused=counts[0],differences=counts[1]))
    return rows


if __name__ == '__main__':
    assert __debug__
    primes = (2,3,5,7,11)
    rows = []
    for k in range(len(primes)+1):
        ps = primes[:k]
        s,v = unconditional(ps)
        if k == 0:
            assert s == Q(5,18)
        else:
            assert 0 < s-last <= Q(1,3)*(v-old)
        rows.append(dict(S=ps, value=str(s), approximation=round(float(s),12),
                         conditional_all=str(conditional(ps)), factor=str(v)))
        last,old = s,v
    print(json.dumps(dict(prefixes=rows, balance=check_balance()),indent=2))

