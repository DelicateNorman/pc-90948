"""Adversarial independent checks for the stack estimate."""
from fractions import Fraction as F
from itertools import product
from math import prod, log
from decimal import Decimal, getcontext


def check(condition):
    if not condition:
        raise ValueError("test failed")


def lengths(w):
    cuts = [0] + [i for i in range(1, len(w)) if w[i] != w[i-1]] + [len(w)]
    return [b-a for a,b in zip(cuts,cuts[1:])]


def bridge():
    count = 0
    for a,b,c in product((1,2,7,57,513),repeat=3):
        # Triple merger. The first step creates an expanded neighbor for the second.
        w = "A"*a + "B" + "A"*b + "C" + "A"*c
        first = w.replace("B","A")
        last = first.replace("C","A")
        D, E, G = map(lambda u:prod(lengths(u)),(w,first,last))
        check(F(D,E)==F(a*b,a+1+b) and F(E,G)==F((a+1+b)*c,len(w)))
        check(F(D,G)==F(a*b*c,len(w)) and F(D,G)<=len(w)**2)
        count += 1
    print("Bridge checks:",count)


def columns(x):
    return [(min(a,b),max(a,b)) for a,b in zip(x,x[1:])]


def excursion():
    # Build arbitrary lengths with a single defect at position i followed
    # by a long constant suffix in the opposite order.
    count = 0
    for n in (1,2,10,11,100,103):
        for i in range(n):
            x = [k%2 for k in range(n+1)]
            y = x[:i+1] + [1-z for z in x[i+1:]]
            I,J = map(columns,(x,y))
            check([k for k in range(n) if I[k] != J[k]]==[i])
            check(x[-1]!=y[-1] and len(set(I[i+1:]))<=1)
            check(prod(lengths(I)) == n and prod(lengths(J))==max(1,i)*max(1,n-1-i))
            count += 1
    print("Unclosed final excursions:",count)


def costs():
    def dist(a,b,h,k):
        lo,hi = sorted((h,k))
        overlap = max(0,1+min(hi,b)-max(lo,a))
        return (b-a+1)+(hi-lo+1)-2*overlap
    count = 0
    for b in range(10):
        for h in range(-20,21):
            dc = [dist(0,b,h,k) for k in range(-60,61)]
            check(dc.count(0)<=1)
            for d in range(1,22):
                check(dc.count(d)<=8*d)
            count += 1
    print("Incoming height and interval tests:",count)


def lower():
    getcontext().prec = 80
    v = [1,3,6,6,3,1]
    size = len(v)
    pi = [F(a*a,92) for a in v]
    # Compute B directly by averaging contact counts over triples.
    b = F(0)
    for a,x,y in product(range(size), repeat=3):
        u,w = x-a,y-x
        touch = min(abs(u),abs(w)) if u*w<0 else 0
        b += pi[a]*pi[x]*pi[y]*(1+abs(u)-touch)
    check(b == F(6201,4232))
    for s in map(F,("1/4","1/1000","1/100000000","1/10000000000000000000000000")):
        def dec(f):
            return Decimal(f.numerator)/Decimal(f.denominator)
        def entries(i):
            row = [F(0)]*size
            for j in range(size):
                if abs(i-j)==1:
                    row[j]=s*F(v[j],v[i])
            row[i] = 1-sum(row)
            return row
        P = [entries(i) for i in range(size)]
        for j in range(size):
            check(sum(pi[i]*P[i][j] for i in range(size))==pi[j])
        rate = sum(dec(pi[i]*P[i][j])*(-dec(P[i][j]).ln()+abs(i-j)*dec(s).ln())
                   for i,j in product(range(size),repeat=2) if P[i][j])
        check(rate >= dec(s*(1-3*s)*F(39,23)))
        check(rate <= dec(s*F(39,23)))
    print("Triple-contact B:",b)
    print("A(s)/(s B) at 1e-25:",str(rate/dec(s*b))[:29])


if __name__ == "__main__":
    bridge()
    excursion()
    costs()
    lower()
