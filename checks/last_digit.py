"""Check the last-digit rules on two polynomial ideals by exhaustive enumeration.

The depth rule is intentionally nonmonotone. The comparisons use integers.
"""
from collections import Counter
import json


def valuation(x, p, k):
    a = 0
    while a < k and x%p == 0:
        a += 1
        x //= p
    return a


def orders(x,y,p,k):
    return (min(valuation(x*x,p,k),valuation(y,p,k)),
            min(valuation(x-y,p,k),valuation(y*y,p,k)))


def weight(c):
    return max(c)+2*(sum(c)%2)


def main():
    report = Counter()
    for p in (2,3,5):
        for j in (1,2,3):
            q = p**j
            for x in range(q):
                for y in range(q):
                    # Both lists have a unit partial derivative. Whenever
                    # the order reaches j the next digit system is affine.
                    z = orders(x,y,p,j)
                    directions = [(a,b) for a in range(p) for b in range(p)]
                    for a,b in directions:
                        X,Y = x+q*a,y+q*b
                        c = orders(X,Y,p,j+1)
                        selected = max(c) <= j and weight(c)==j
                        higher_1 = (z[0]==j and
                                    (x*x//q+2*x*a)%p==0 and (y//q+b)%p==0)
                        higher_2 = (z[1]==j and
                                    ((x-y)//q+a-b)%p==0 and (y*y//q+2*y*b)%p==0)
                        predicted = weight(z)==j and not higher_1 and not higher_2
                        assert selected == predicted
                        if selected:
                            assert c == z
                        report["next_digit"] += 1
                        report["hits"] += int(selected)
                        report["excluded"] += int(higher_1 or higher_2)
                    # Singular shifts in (x^2,y^2) at a zero mod p leave
                    # the truncated order unchanged on the last digit.
                    if j>=2 and x%p==0 and y%p==0:
                        def squared_order(X,Y):
                            return min(valuation(X*X,p,j),valuation(Y*Y,p,j))
                        assert squared_order(x,y)==squared_order(x%(q//p),y%(q//p))
                        report["singular_free_digit"] += 1
    vectors = [(i,j) for i in range(20) for j in range(20)]
    for x,y in vectors:
        for a,b in vectors:
            assert weight((a+x,b+y)) <= weight((a,b))+weight((x,y))
            report["subadditivity"] += 1
    assert weight((1,0))>weight((2,0))
    print(json.dumps(report,indent=2,sort_keys=True))


if __name__ == '__main__':
    main()

