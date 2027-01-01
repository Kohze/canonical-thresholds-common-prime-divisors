"""Exact finite checks for the path and its spectral weights.

Use no floating point Fourier transform. Project the centered residue count
by averaging in each congruence class, then invert on the divisor lattice.
Check the normalizing constants and compare actual covariances with the
empirical divisor clock at selected observation lengths.
"""
from fractions import Fraction as Q
from math import gcd, prod
from itertools import product
import json


def factors(m):
    p = 2
    while p*p <= m:
        if m%p==0:
            yield p
            while m%p==0:
                m //= p
        p += 1
    if m>1:
        yield m


def path_check(m):
    ps = list(factors(m))
    R = prod(ps)
    phi = prod(p-1 for p in ps)
    ds = sorted(prod(p for p,b in zip(ps,bits) if b)
                for bits in product([0,1],repeat=len(ps)))
    bins = {d: [0]*d for d in ds}
    g = []
    # G_R scaled by 2*phi. The count at t runs from 0 through t-1.
    z = phi
    for t in range(R):
        g.append(z)
        z += 2*(R*(gcd(t,R)==1)-phi)
    assert z==phi and sum(g)==0
    var = sum(x*x for x in g)
    assert 3*var == R*phi*(2**len(ps)*R-phi)
    # Bins of exact denominator d, scaled by a further factor R.
    for d in ds:
        a = bins[d]
        for j,y in enumerate(g):
            a[j%d] += d*y
        for b in ds:
            if b<d and d%b==0:
                for j in range(d):
                    a[j] -= bins[b][j%b]
        weight = Q(sum(x*x for x in a),R*d*var)
        expected = (prod(Q(p+1,p-1) for p in ps if d%p==0)
                    / (2**len(ps)*Q(R,phi)-1) if d>1 else 0)
        assert weight==expected
    for t,v in enumerate(g):
        assert sum(bins[d][t%d] for d in ds)==v*R

    # Exact unscaled covariance ratios, with integer and half-integer lengths.
    def delta(j):
        # j is twice the length. Return j times the path in units of g.
        q,b = divmod(j,2)
        c = 2*sum(g[t%R] for t in range(q))
        row = []
        for t in range(R):
            row.append(j*g[t]-c-b*g[(t+q)%R])
            c += 2*(g[(t+q)%R]-g[t])
        if m<=120:
            for t,x in enumerate(row):
                assert x==sum(g[t]-g[(t+i//2)%R] for i in range(j))
        assert not sum(row)
        return row

    rows = []
    L = sorted(set([2,3,2*m]+[2*d for d in ds]))
    for j in L:
        a = delta(j)
        if j==2:assert not any(a)
        if j==2*m:assert a==[j*y for y in g]
        v = Q(sum(x*x for x in a),var*j*j)
        cov = Q(sum(x*y for x,y in zip(a,g)),var*j)
        if j in (2,3,2*m) or j==2*ds[len(ds)//2]:
            tau = [d for d in range(1,m+1) if m%d==0]
            F = Q(sum(2*d<=j for d in tau),len(tau))
            rows.append(dict(length=str(Q(j,2)),var=str(v),cov_endpoint=str(cov),F=str(F)))
    return dict(m=m,R=R,denominators=len(ds)-1,lengths=len(L),values=rows)


if __name__=='__main__':
    assert __debug__
    runs = [path_check(m) for m in list(range(2,121))+[210,2310,30030,65536]]
    print(json.dumps(dict(moduli=len(runs),bins=sum(r['denominators'] for r in runs),
                          lengths=sum(r['lengths'] for r in runs),examples=runs[-4:]),indent=2))

