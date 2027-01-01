"""Rigorous bounds on the X^-1 log X coefficient for the squared gcd in 3D.

Python 3.10+ standard library. The arithmetic uses exact fractions.
The estimate of the omitted variance is proved in the manuscript.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod, isqrt
from itertools import product
import json
import argparse


def primes(y):
    return [p for p in range(2,y+1) if all(p%d for d in range(2,isqrt(p)+1))]


def squarefree(pr):
    out = [(1,1)]
    for p in pr:
        out += [(p*r,-mu) for r,mu in out]
    return out


@lru_cache(None)
def phi(j,u,D):
    # Integral of binom(3,j) v^j (1-v)^(3-j) max(0,3v-u/D).
    a = min(1,max(0,F(u,3*D)))
    return sum(comb(3,j)*comb(3-j,i-j)*(-1)**(i-j)*
               (F(3,i+2)*(1-a**(i+2))-F(u,D*(i+1))*(1-a**(i+1)))
               for i in range(j,4))


def convolve(A,B):
    C = Counter()
    for a,r in A.items():
        for b,s in B.items():
            C[a+b]+=r*s
    return C


def conditional(pr):
    # pr consists of the small primes NOT dividing the gcd.
    P = prod(pr)
    D = prod(p**3-1 for p in pr)
    divs = squarefree(pr)
    dist = [Counter() for _ in range(4)]
    for N in range(P):
        c = [Counter(), Counter()]
        for a,b in product(range(P),range(2)):
            value = sum(mu*(P//r)**3*(r*(a%r < N%r+b)-N%r) for r,mu in divs)
            c[b][value]+=1
        assert sum(u*h for u,h in c[0].items())==0
        assert sum(u*h for u,h in c[1].items())==P*D
        for j in range(4):
            w = Counter({0:1})
            for i in range(3):
                w = convolve(w,c[int(i<j)])
            dist[j].update(w)
    assert all(sum(h.values())==P**4 for h in dist)
    return sum(phi(j,u,D)*num for j in range(4) for u,num in dist[j].items())/P**4


def approx(pr):
    total = F()
    for mask in product((False,True),repeat=len(pr)):
        selected = [p for p,b in zip(pr,mask) if b]
        weight = prod(F(p-1 if b else 1,p) for p,b in zip(pr,mask))
        total += weight*conditional(selected)
    return total


def variance_product(pr):
    return prod(F(1)+F((p-1)*(p*p-1),p*(p**3-1)**2) for p in pr)


def bounds(y):
    pr = primes(y)
    m = approx(pr)
    P = 100
    # Extra variance factors are <=1+p^-4. The product beyond P is
    # <=1/(1-sum_{n>P} n^-4) <=1/(1-1/(3P^3)).
    extra = variance_product(primes(P))/(1-F(1,3*P**3))-variance_product(pr)
    T = 5000
    S = 10**20
    zlo = F(sum(S//j**3 for j in range(1,T+1)),S)
    zhi = zlo+F(T,S)+F(1,2*T*T)
    low = m/(2*zhi)
    high = (m+extra/3)/(2*zlo)
    assert 0<low<=high<1
    return dict(y=y,primes=pr,lower=(low*10**10).__floor__(),
                upper=(high*10**10).__ceil__())


if __name__=="__main__":
    assert approx([])==F(5,18)
    parser = argparse.ArgumentParser()
    parser.add_argument('--quick', action='store_true', help='stop at 5 instead of 7')
    args = parser.parse_args()
    results = [bounds(y) for y in (1,2,3,5,7) if y<=5 or not args.quick]
    assert all(a["lower"]<=b["lower"] and a["upper"]>=b["upper"]
               for a,b in zip(results,results[1:]))
    print(json.dumps(dict(denominator=10**10,runs=results),indent=2))
