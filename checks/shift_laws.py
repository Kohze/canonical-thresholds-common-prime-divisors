"""Exact finite checks of moment separation and cyclic interval normalization.

The relation counts are for the unweighted character support. A nonzero
excess is a witness against universal moment matching on that support.
No finite separation in this file establishes an asymptotic estimate.
"""
from collections import Counter
from itertools import product
from math import gcd, prod
import json


def divisors(primes):
    return [prod(p for p,flag in zip(primes,row) if flag)
            for row in product((False,True),repeat=len(primes))]


def relations(small, large, H):
    # A character is represented by its numerator on the common period R.
    # A character on independent copies has one such numerator per group.
    R = prod(small+large)
    groups = divisors(large)
    frequencies = []
    for i, g in enumerate(groups):
        for b in divisors(small):
            d = b*g
            for h in range(-H,H+1):
                if d>1 and -d < 2*h <= d and gcd(h,d)==1:
                    v = h*(R//d) % R
                    frequencies.append((v,tuple(v*(j==i) for j in range(len(groups)))))
    assert len({v for v,w in frequencies}) == len(frequencies)
    counts,split = Counter(),Counter()
    for x,u in frequencies:
        for y,v in frequencies:
            counts[(x+y)%R] += 1
            split[tuple((a+b)%R for a,b in zip(u,v))] += 1
    # Pair sums are symmetric. The sum of squared counts is the
    # number of ordered fourth-order relations.
    four = sum(k*k for k in counts.values())
    four_ind = sum(k*k for k in split.values())
    three = sum(counts[x] for x,u in frequencies)
    three_ind = sum(split[u] for x,u in frequencies)
    assert four>=four_ind and three>=three_ind
    # Check the counting method by direct summation for tiny supports.
    if len(frequencies)<=20:
        direct = sum((a+b+c+d)%R==0 for (a,_),(b,_),(c,_),(d,_)
                     in product(frequencies,repeat=4))
        assert direct==four
    return dict(small=small,large=large,H=H,R=R,frequencies=len(frequencies),
                third=[three,three_ind],fourth=[four,four_ind])


def cyclic(m):
    # 2*m times the centered counting discrepancy at u=0,...,m-1.
    phi=sum(gcd(i,m)==1 for i in range(m))
    z=[]
    c=0
    for i in range(m):
        c += gcd(i,m)==1
        z.append(2*m*c-phi*(2*i+1))
    assert sum(z)==0
    for h in range(m+1):
        for u in range(m):
            count=sum(gcd(j,m)==1 for j in range(u+1,u+h+1))
            assert z[(u+h)%m]-z[u]==2*(m*count-h*phi)
    return m*(m+1)


if __name__=='__main__':
    assert __debug__
    runs=[relations(s,l,h) for s,l,h in (
        ([],[2,3],1), ([2],[3,5],1), ([2],[11,101],1),
        ([2,3],[7,11],2), ([2,3],[101,103],2),
        ([2,3],[101,1009],2), ([2,3],[101,1009,10007],3))]
    assert any(v['fourth'][0]>v['fourth'][1] for v in runs)
    assert any(v['fourth'][0]==v['fourth'][1] for v in runs)
    print(json.dumps(dict(cyclic_intervals=sum(cyclic(m) for m in range(2,61)),
                          tests=runs),indent=2))

