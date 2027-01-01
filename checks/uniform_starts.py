"""Exact tests for the short-period expansion, including exceptional starts."""
from math import gcd,prod
from fractions import Fraction as Q
import json


def primes(m):
    return [p for p in range(2,m+1) if m%p==0 and all(p%q for q in range(2,p))]


def mobius(ps):
    table={1:1}
    for p in ps:table.update({d*p:-v for d,v in table.items()})
    return table


def test(m,n):
    ps=primes(m)
    R=prod(ps)
    mu=mobius(ps)
    small=[d for d in mu if d<=n]
    # Choose the largest initial set whose entire subcubes stay on one side.
    best=[]
    for i in range(len(ps)+1):
        B=prod(ps[:i])
        if all(d>n or d*B<=n for d in mobius(ps[i:])):
            best=ps[:i]
    B=prod(best)
    far=[d for d in mobius(ps[len(best):]) if d>n]
    assert set(d*b for d in far for b in mobius(best))==set(mu)-set(small)
    # Use integer units of 1/(2R) throughout the sawtooth check.
    w=[sum(mu[d]*(d-1-2*(t%d))*(R//d) for d in small) for t in range(R)]
    assert sum(w)==0
    slope=sum(mu[d]*(R//d) for d in small)
    if B>1:assert w[0]==-slope
    var=Q(sum(x*x for x in w),4*R**3)
    assert 12*var==sum(Q(mu[d]*mu[e]*(gcd(d,e)**2-1),d*e)
                       for d in small for e in small)
    phi=sum(gcd(i,R)==1 for i in range(R))
    for d in small:
        assert sum(Q(mu[d]*mu[e]*gcd(d,e)**2,d*e) for e in mu)==Q(phi,R)
    errors=[int(gcd(i,B)==1)*sum(mu[d] for d in far if i%d==0)
            for i in range(R)]
    worst=0
    for u in range(R):
        misses=total=0
        for h in range(1,n+1):
            t=(u+h-1)%R
            total+=int(gcd(t,R)==1)
            misses+=errors[t]
            assert 2*R*(total-misses)==2*h*slope+w[t]-w[u-1]
            assert abs(misses)<=len(far)
            if u==1:assert misses==0
            worst=max(worst,abs(misses))
    return R*n,int(B>1 and bool(far)),worst


if __name__=='__main__':
    assert __debug__
    runs=[]
    for n in (3,7,17,45):
        rows=[test(m,n) for m in range(2,241)]
        runs.append(dict(n=n,prefixes=sum(z[0] for z in rows),
                         nontrivial_groups=sum(z[1] for z in rows),
                         largest_absolute_correction=max(z[2] for z in rows)))
    print(json.dumps(dict(moduli=239,runs=runs),indent=2))

