"""Independent finite tests for the family of two points and the critical cube law.

Count all product-generator congruences, including the sensitive second
point. Compare with the local formula. Also compare the first coefficient
of a periodic cube count against interpolation from exact counts.
Only finite identities are checked.
"""
from itertools import product
from fractions import Fraction
import json


def triples(m):
    return product(range(m), repeat=3)


def generators(a, x, y, z):
    return (u*v for u in (x*x, y*y, z**(2*a+1))
            for v in (x-1, y, z))


def hits(a, t, modulus):
    return all(v % modulus == 0 for v in generators(a, *t))


def order_test(a, t, p, j):
    return hits(a, t, p**j) and not hits(a, t, p**(j+1))


def count(a, p, j):
    b = 2*a+1
    n = p**j
    total = sum(hits(a, t, n) for t in triples(n))
    exact = 1 + p**(3*j - 2*((j+1)//2) - (j+b-1)//b)
    assert total == exact
    return dict(a=a, p=p, j=j, count=total, modulus=n)


def critical(a):
    b = 2*a+1
    # In each successive block the weighted exponent decreases
    # by at least 1 when advancing TWO blocks.
    powers = [j-2*((j+1)//2)-(j+b-1)//b for j in range(1, 4*b+1)]
    active = [j+1 for j, v in enumerate(powers) if v == -1]
    assert active == list(range(2, 2*a+1, 2)) and max(powers) == -1
    assert all(v - w == 2 for v,w in zip(powers, powers[2*b:]))
    return dict(a=a, critical=active)


def coefficient(a, d, z, k):
    # The only primes in d are 2 and 3. Their product L=6 gives
    # one digit at either prime, including the nonselected one.
    def accepts(t):
        return all(order_test(a, t, p, j) for p,j in orders.items())

    orders = {}
    w = d
    for p in (2,3):
        orders[p] = 0
        while w % p == 0:
            w //= p
            orders[p] += 1
    assert w == 1
    L = 6
    step = d*L
    assert 0 <= k < step

    def lifts():
        for u in triples(L):
            t = tuple(zi+d*ui for zi,ui in zip(z,u))
            if accepts(t):
                yield t
    kept = list(lifts())
    eta = Fraction(len(kept), L**3)
    assert 0 < eta <= 1

    # h is the linear coefficient in d/X after normalizing by d^-3.
    h = sum(sum(step*(ti<=k)-k for ti in t) for t in kept)
    h = Fraction(h, L**3*d)
    # Count the actual points, without using the periodic formula.
    # This cubic in X has leading coefficients eta/d^3 and h/d^2.
    values = []
    for side in range(k, k+4*step, step):
        box = (range(zi, side+1, d) for zi in z)
        values.append(sum(accepts(t) for t in product(*box)))
    assert values[3]-3*values[2]+3*values[1]-values[0] == 6*len(kept)
    quad = Fraction(values[2]-2*values[1]+values[0], 2*step**2)
    assert quad - 3*(k+step)*eta/d**3 == h/d**2
    return dict(a=a, d=d, z=z, side_residue=k, accepted=len(kept),
                eta=str(eta), h=str(h), counts=values)


if __name__ == '__main__':
    assert __debug__
    runs = [count(a,p,j) for a in (1,2,3) for p,J in ((2,6),(3,3),(5,2))
            for j in range(1,J+1)]
    slopes = [coefficient(a,d,z,k) for a,d,z in (
        (1,2,(1,2,2)), (2,3,(1,3,3)), (3,4,(1,4,4)),
        (2,4,(2,4,2)), (1,6,(1,6,6)), (1,12,(10,12,6)))
        for k in (0,1,3*d+1,6*d-1)]
    print(json.dumps(dict(local_counts=runs, critical=[critical(a) for a in (1,2,3,4,10,40)],
                          first_coefficients=slopes),indent=2))

