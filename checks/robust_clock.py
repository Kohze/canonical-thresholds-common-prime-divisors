"""Exact variance encoder for recovery with a known upper bound on errors.

The encoder reads each block, storing three cumulative regression sums.
The returned binary string codes a nondecreasing quantized path.
The decoder needs only the length of the string and its bits.
"""
from fractions import Fraction as Q
from math import gcd,isqrt
from itertools import product,combinations_with_replacement
from statistics import median
import json


def powers(L,J):
    for i in range(1,J+1):
        a,b=1,L+1
        z=L**i
        while b-a>1:
            x=(a+b)//2
            if x**J<=z:a=x
            else:b=x
        yield a


def scales(word,hs):
    y=s=t=q=h=0
    out=[]
    for end in hs:
        while h<end:
            y+=int(word[h])
            h+=1
            s+=y
            t+=h*y
            q+=y*y
        if h<3:
            out.append(Q(0))
        else:
            ss=(h*q-s*s)*(h*h-1)-3*(2*t-(h+1)*s)**2
            assert ss>=0
            out.append(Q(ss,h*h*(h*h-1)))
    return out


def pooled(a):
    rows=[]
    for x in a:
        rows.append((x,1))
        while len(rows)>1 and rows[-2][0]*rows[-1][1]>rows[-1][0]*rows[-2][1]:
            z,i=rows.pop()
            w,j=rows.pop()
            rows.append((z+w,i+j))
    return [z/i for z,i in rows for _ in range(i)]


def pack(vals):
    j=0
    msg=[]
    for v in vals:
        assert j<=v<=len(vals)
        msg.extend([1]*(v-j))
        msg.append(0)
        j=v
    assert j==len(vals)
    return msg


def unpack(msg):
    s=0
    vals=[]
    for b in msg:
        if b:s+=1
        else:vals.append(s)
    assert len(msg)==2*s and len(vals)==s and vals[-1]==s
    return vals


def block_path(block,hs):
    v=scales(block,hs)
    r=[min(Q(1),z/v[-1]) if v[-1] else Q(0) for z in v]
    r[-1]=Q(1)
    return [round(len(hs)*x) for x in pooled(r)]


def encode(word,Y,E,k):
    J=k//2
    L=min(isqrt(Y),len(word)//(2*E+1))
    if J<1 or L<1:return []
    hs=list(powers(L,J))
    curves=[block_path(word[i*L:(i+1)*L],hs) for i in range(2*E+1)]
    return pack([median(col) for col in zip(*curves)])


def decode(msg):
    """Values at j/(2J), 0 through 2J. Interpolate between them."""
    if not msg:return [Q(0),Q(1)]
    a=[Q(0)]+[Q(x,len(msg)) for x in unpack(msg)]
    return a+[1-z for z in reversed(a[:-1])]


def direct(word):
    n=len(word)
    if n<3:return Q(0)
    y=[sum(word[:i]) for i in range(1,n+1)]
    mx=Q(n+1,2)
    my=Q(sum(y),n)
    slope=sum((i-mx)*z for i,z in enumerate(y,1))/sum((i-mx)**2 for i in range(1,n+1))
    return sum((z-my-slope*(i-mx))**2 for i,z in enumerate(y,1))/n


if __name__=='__main__':
    assert __debug__
    trials=paths=changes=0
    for n in range(1,11):
        for word in product((0,1),repeat=n):
            assert scales(word,[n])[0]==direct(word)
            trials+=1
    for J in range(1,9):
        for initial in combinations_with_replacement(range(J+1),J-1):
            v=list(initial)+[J]
            assert unpack(pack(v))==v
            paths+=1
    n,E,J=45,1,6
    L=n//3
    hs=list(powers(L,J))
    for m in (30,42,55,77,105):
        for u in range(m):
            word=[int(gcd(i,m)==1) for i in range(u,u+n)]
            orig=[block_path(word[i*L:(i+1)*L],hs) for i in range(3)]
            for j in range(n):
                b=j//L
                block=word[b*L:(b+1)*L]
                block[j%L]^=1
                other=[x for i,x in enumerate(orig) if i!=b]
                changed=block_path(block,hs)
                result=[median(col) for col in zip(*other,changed)]
                assert all(min(x,y)<=r<=max(x,y) for x,y,r in zip(*other,result))
                assert unpack(pack(result))==result
                if j%L==0:
                    alt=word.copy()
                    alt[j]^=1
                    msg=encode(alt,L**2,E,2*J)
                    assert msg==pack(result)
                    f=decode(msg)
                    assert sorted(f)==f and all(x+y==1 for x,y in zip(f,reversed(f)))
                changes+=1
    print(json.dumps(dict(binary_words=trials,round_trips=paths,single_flips=changes),indent=2))

