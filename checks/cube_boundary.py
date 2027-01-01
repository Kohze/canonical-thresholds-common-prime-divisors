"""Integer checks for the sharp-cube expansion in dimension five.

Python 3.10+ standard library. The displayed intervals concern the actual
distance and the limiting coefficient separately. The higher coefficients
are checked in the finite Mobius identity, before estimating any tail.
"""
from functools import lru_cache
from itertools import product
from math import gcd, comb
import json

S = 10**30
T = 100000


def ceil_ratio(a, b):
    return -(-a//b)


def mobius(N):
    mu = [1]*(N+1)
    prime = [True]*(N+1)
    for p in range(2, N+1):
        if prime[p]:
            for m in range(p, N+1, p):
                mu[m] *= -1
                prime[m] = False
            for m in range(p*p, N+1, p*p):
                mu[m] = 0
    return mu


@lru_cache(None)
def primitive(n):
    # Split the full cube by its exact gcd.
    return n**5-sum(primitive(n//j) for j in range(2, n+1))


def first_coefficient(X, mu):
    # Half of the l^1 norm. Integer rounding is downwards per signed term.
    mass = terms = 0
    for d in range(1, T+1):
        b = 0
        for r in range(1, T//d+1):
            if mu[r]:
                q = d*r
                b += (-5*mu[r]*(X%q)*S)//q**5
                terms += 1
        mass += abs(b)
    # sum_{dr>T} (dr)^-4 <= (4/3 H_T + 4/9) T^-3.
    # H_T <= 1+log T < 13 for T = 10^5, so 18 suffices.
    err = terms + ceil_ratio(5*18*S, T**3)
    return max(0, (mass-err)//2), ceil_ratio(mass+err, 2)


def zeta_interval():
    lower = sum(S//m**5 for m in range(1, T+1))
    upper = lower + T + ceil_ratio(S, 4*T**4)
    return lower, upper


def scaled_distance(X, zl, zu):
    # Sum positive sample excesses. The model tail is never a positive excess.
    lo = hi = total = 0
    for d in range(1, X+1):
        c = primitive(X//d)
        total += c
        lo += max(0, S*c//X**5-ceil_ratio(S*S, zl*d**5))
        hi += max(0, ceil_ratio(S*c, X**5)-S*S//(zu*d**5))
    assert total == X**5
    return lo*X, hi*X


def check_polynomial(mu):
    from fractions import Fraction
    tests = 0
    for X in range(1, 101):
        for d in range(1, X+1):
            b = [Fraction() for h in range(6)]
            for r in range(1, X//d+1):
                q = r*d
                for h in range(6):
                    b[h] += Fraction(mu[r]*comb(5, h)*(-(X%q))**h, q**5)
            n = sum(b[h]*X**(5-h) for h in range(6))
            assert n == primitive(X//d)
            assert abs(sum(b[h]*X**(5-h) for h in (4, 5))) <= (
                sum(Fraction(6*X, d*r) for r in range(1, X//d+1)))
            tests += 1
    return tests


def interval(x):
    def fmt(z):
        return f"{z//10**9}.{z%10**9:09d}"
    return [fmt(x[0]*10**9//S), fmt(ceil_ratio(x[1]*10**9, S))]


def main():
    mu = mobius(T)
    for n in range(1, 11):
        assert primitive(n) == sum(gcd(*a)==1 for a in product(range(1, n+1),repeat=5))
    z = zeta_interval()
    rows = []
    for X in (30029, 30030, 30031, 30032):
        delta = scaled_distance(X, *z)
        A = first_coefficient(X, mu)
        rows.append(dict(X=X, scaled_tv=interval(delta), leading=interval(A)))
    print(json.dumps(dict(direct_cubes=10, finite_polynomials=check_polynomial(mu),
                          cutoff=T, rows=rows), indent=2))


if __name__ == "__main__":
    main()
