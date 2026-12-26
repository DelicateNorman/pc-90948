"""Finite audits for PC-90948. Python 3.9+, standard library only."""
from fractions import Fraction as F
from itertools import groupby, product
from math import prod, isqrt


def require(ok):
    if not ok:
        raise ValueError("failed identity or bound")


def reject(call):
    try:
        call()
    except ValueError:
        return
    raise RuntimeError("negative control accepted")


def denom(word):
    return prod(len(list(block)) for _, block in groupby(word))


def upper_root(a, b):
    # Rigorous upper rounding of sqrt(a/b) in units of 1/10000.
    return 1 + isqrt(a * 10**8 // b)


def partitions(n, w=()):
    if n == 0:
        yield w
    else:
        for c in range(max(w, default=-1) + 2):
            yield from partitions(n-1, w+(c,))


def ranges(w):
    out = []
    cursor = 0
    for _, g in groupby(w):
        last = cursor + len(list(g))
        out.append((cursor, last))
        cursor = last
    return out


def words():
    counts = [0, 0, 0]
    for n in range(1, 8):
        for w in partitions(n):
            counts[0] += 1
            D = denom(w)
            # One fresh symbol per changed position covers larger alphabets.
            edits = [[w[:i]+(a,)+w[i+1:] for a in range(max(w)+3)
                      if a != w[i]] for i in range(n)]
            one = []
            pairs = 0
            for i in range(n):
                counts[1] += len(edits[i])
                one.append(upper_root(D, min(map(denom, edits[i]))))
                for j in range(i+1, n):
                    if len(set(w[i+1:j])) > 1:
                        continue
                    counts[2] += len(edits[i]) * len(edits[j])
                    best = min(denom(u[:j]+v[j:]) for u in edits[i] for v in edits[j])
                    pairs += upper_root(D, best)
            require(pairs <= 4096*n*10000)
            runs = ranges(w)
            for k, (a, b) in enumerate(runs):
                total = sum(one[max(0, a-1):b+1])
                M = runs[min(k+1, len(runs)-1)][1] - runs[max(0, k-1)][0]
                require(total**2 <= 16**2*M*10**8)
    # Omitting neighboring runs is false for a long bridge over a singleton.
    w = (0,)*600 + (1,) + (0,)*600
    reject(lambda: require(denom(w) <= 16**2 * denom((0,)*1201)))
    print("Word types, single edits, pair edits:", *counts)


def ordered_sites(path):
    for i, (a, b) in enumerate(zip(path, path[1:])):
        for z in range(a, b + (1 if b >= a else -1), 1 if b >= a else -1):
            yield (i, z)


def mirror(path):
    return tuple(z-path[-1] for z in reversed(path))


def table(path):
    sites = list(ordered_sites(path))
    n = len(path)-1
    require(len(set(sites)) == len(sites))
    contacts = sum(abs(x-y)+abs(z-w)==1 for i,(x,z) in enumerate(sites)
                   for y,w in sites[i+2:])
    steps = [0]+[b-a for a,b in zip(path,path[1:])]+[0]
    twice = sum(abs(a+b) for a,b in zip(steps, steps[1:]))
    require(2*(len(sites)-contacts) == 2*n+twice)
    require(mirror(mirror(path)) == path)
    return set(sites), tuple(frozenset(z for k,z in sites if k==i)
                            for i in range(n))


def check_excursions(x, y, I, J):
    defects = [i for i,(a,b) in enumerate(zip(I,J)) if a != b]
    active = []
    for i in defects:
        if not active:
            require(x[i] == y[i])
        else:
            require(x[i] != y[i])
            require(len(set(I[active[-1]+1:i])) <= 1)
        active.append(i)
        if x[i+1] == y[i+1]:
            require(len(active) >= 2)
            active = []
    if active:
        require(x[-1] != y[-1])
        require(len(set(I[active[-1]+1:])) <= 1)
    else:
        require(x[-1] == y[-1])


def stacks():
    T = {(0,)+u:table((0,)+u) for n in range(1,6)
         for u in product(range(-1,2),repeat=n)}
    count = same = 0
    for x,(S,I) in T.items():
        # A second plane starts opposite the last site of the first.
        mirror_sites = set(ordered_sites(mirror(x)))
        for y,(U,J) in T.items():
            count += 1
            placed = {(len(I)-1-i,x[-1]+z) for i,z in U}
            physical = len(S & placed)-1
            require(2*physical == len(S)+len(U)-len(mirror_sites ^ U)-2)
            if len(x) == len(y):
                same += 1
                check_excursions(x,y,I,J)
                require(len(S^U) <= 2*sum(abs(a-b) for a,b in zip(x,y)))
                if x[-1] == y[-1] == 0:
                    require(len(S^U) == len(mirror_sites ^ set(ordered_sites(mirror(y)))))
    # A swap may leave a long run unchanged, and omitting reflection fails.
    x = (0,) + (1,0)*18
    y = (0,0) + (1,0)*17 + (0,)
    S,I = table(x)
    U,J = table(y)
    check_excursions(x,y,I,J)
    require(len(S^U)==2)
    reject(lambda: require(len(S^U) >= sum(a != b for a,b in zip(x,y))))
    z = (0,1,3)
    reject(lambda: require(set(ordered_sites(z)) == set(ordered_sites(mirror(z)))))
    print("Planar paths, ordered pairs, equal-length-in-columns pairs:",len(T),count,same)


def analytic():
    v = (1,3,6,6,3,1)
    # Recompute B by cut probabilities rather than endpoint enumeration.
    N = sum(x*x for x in v)
    cuts = [F(sum(x*x for x in v[:k]),N) for k in range(1,len(v))]
    B = 1 + sum(c*(1-c) for c in cuts)
    r = [F(sum(v[j] for j in range(len(v)) if abs(i-j)==1),x)
         for i,x in enumerate(v)]
    A = sum(F(x*x,N)*h for x,h in zip(v,r))
    require(max(r)==3 and A==F(39,23) and B==F(6201,4232))
    require(A/B==F(184,159))
    reject(lambda: require(A/B>=F(7,6)))
    q = F(1,4096)
    require(8/(1-q)**2 <= 10 and 3*64*10*q < F(1,2))
    require(2*4096**2==2**25)
    require((1+q*q)/(1-q*q)<4 and 2*q*q*(1+2*q)/(1-2*q)<1)
    print("A'(0), B, ratio:",A,B,A/B)


if __name__ == "__main__":
    words()
    stacks()
    analytic()
    print("Passed. Four false variants rejected.")
