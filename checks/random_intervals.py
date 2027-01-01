"""Independent exact checks on the fixed-length interval formulas.

Compare cyclic endpoint counts with a divisor calculation for two
distinct lengths, both at exponent one half. All ratios use s_m^2,
the single-endpoint variance in the paper. Values other than the
reported decimal summaries use integer and rational arithmetic.
"""
from fractions import Fraction as Q
from math import gcd,isqrt,prod
import json


def primes(m):
    p = 2
    while p*p <= m:
        if m%p==0:
            yield p
            while m%p==0:
                m //= p
        p += 1
    if m>1:
        yield m


def exact(m,direct=True):
    ps = list(primes(m))
    R = prod(ps)
    phi = prod(p-1 for p in ps)
    variance = (2**len(ps)*Q(R,phi)-1)/12
    # Invert the triangular Fourier sum over the divisors.
    # A full set of frequencies of denominator dividing j contributes
    # (j^2-1)/12 - (h mod j)*(j-h mod j)/2 to the covariance.
    data = [(1,1)]
    for p in ps:
        data += [(d*p, f*(p-1)) for d,f in data]
    data.sort()
    def cov(h):
        coeff = {}
        value = Q(0)
        for d,f in data:
            u=h%d
            coeff[d]=d*d-1-6*u*(d-u)-sum(c for a,c in coeff.items() if d%a==0)
            value += Q(coeff[d],12*f*f)
        return value/variance
    h=isqrt(m)
    k=isqrt(4*m)
    assert cov(0)==1
    a,b,c=cov(h),cov(k),cov(k-h)
    ratios = (2*(1-a),2*(1-b),1-a-b+c)
    if direct:
        full=[int(gcd(i,R)==1) for i in range(R)]
        assert sum(full)==phi
        def obs(j):
            # R times centered count on [u,u+j).
            v=sum(full[i%R] for i in range(j))
            out=[]
            for u in range(R):
                out.append(R*v-j*phi)
                v += full[(u+j)%R]-full[u]
            assert sum(out)==0
            return out
        x,y=obs(h),obs(k)
        def inner(A,B):
            return Q(sum(i*j for i,j in zip(A,B)),R*phi*phi)/variance
        assert ratios==(inner(x,x),inner(y,y),inner(x,y))
    return dict(m=m,R=R,h=h,k=k,ratios=[str(r) for r in ratios],
                decimals=[round(float(r),8) for r in ratios])


if __name__=='__main__':
    assert __debug__
    small = [exact(m) for m in range(2,2001)]
    sample = [exact(m) for m in (2310,30030,510510,524288,1000003)]
    def larger(ps):
        assert all(list(primes(p))==[p] for p in ps)
        return exact(prod(ps),False)
    extra = [larger(P) for P in ([2,3,5,7,11,13,17,19,23,29],
                                  [3,11,43,211,997,4001,10007],
                                  [2,3,5,7,11,13,17,1000003])]
    print(json.dumps(dict(direct=len(small)+len(sample),examples=sample,
                          divisor_only=extra),indent=2))

