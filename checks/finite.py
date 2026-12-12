"""Exact finite menu checks for grouped binary-power laws for Erdős 124."""
from fractions import Fraction
from functools import cache
from math import lcm, factorial
from itertools import combinations
import json
from itertools import product
from fractions import Fraction as F
from math import prod, comb
from collections import defaultdict

MENU = {
    2: (2, 8, {(2,): 3333, (2, 3): 5316, (2, 4): 4279, (2, 5): 4547, (2, 6): 3962, (2, 7): 4199, (3,): 2174, (3, 4): 3729, (3, 5): 3418, (4,): 1621, (2, 3, 4): 6200, (2, 3, 5): 6281, (2, 3, 6): 6403, (2, 3, 7): 5982, (2, 4, 5): 5363, (2, 4, 6): 4959, (2, 4, 7): 5050, (2, 4, 8): 4859}),
    3: (1, 5, {(1,): 3934, (1, 2): 6120, (1, 3): 5043, (1, 4): 4760, (1, 5): 4593, (2,): 2035, (1, 2, 3): 6750}),
    5: (1, 3, {(1,): 2753, (1, 2): 3609}),
    6: (1, 3, {(1,): 2536, (1, 2): 3358}),
    7: (1, 2, {(1,): 2292, (1, 2): 3012}),
    10: (1, 2, {(1,): 1958}),
    11: (1, 2, {(1,): 1867}),
    12: (1, 2, {(1,): 1811}),
    13: (1, 2, {(1,): 1746}),
    14: (1, 2, {(1,): 1704}),
    15: (1, 2, {(1,): 1654})
}
N = 2048
S = 10**8
T = 10**24
Q = 10000

def ceildiv(a, b):
    return (a+b-1)//b

def atan_partial(x, n):
    return sum(Fraction((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(n))

assert 16*atan_partial(5,6)-4*atan_partial(239,3) > Fraction(314159,100000)
assert 16*atan_partial(5,7)-4*atan_partial(239,2) < Fraction(3141593,1000000)

@cache
def quadrant(t, dn):
    # Enclosure for cos(pi*t/dn) in first quadrant, units 1/S.
    a, b = 314159*t, 100000*dn
    assert 0 <= 2*t <= dn
    b2, a2 = b*b, a*a
    den = factorial(12)*b**12
    p = den
    for i in range(1,7):
        p += (-1)**i * (factorial(12)//factorial(2*i)) * a2**i * b2**(6-i)
    hi = ceildiv(p*S,den)
    lo = ((p-a**12)*S)//den - 300
    return max(0,lo),min(hi,S)

def cosine(t,dn):
    x = abs((t+dn)%(2*dn)-dn)
    if 2*x <= dn:
        return quadrant(x,dn)
    lo,hi = quadrant(dn-x,dn)
    return -hi,-lo

def trig_ceiling(d,t,terms):
    # terms lists (nonnegative coefficient, frequency), with sum of
    # coefficients equal to the normalization. Midpoint plus Lipschitz error.
    lo = hi = degree = mass = 0
    for c,k in terms:
        l,h = cosine((2*t+1)*k,2*d*N)
        lo += c*l
        hi += c*h
        degree += c*abs(k)
        mass += c
    return min(S,ceildiv(max(hi,-lo)+ceildiv(3141593*S*degree,2000000*d*N),mass))

@cache
def weights(d,terms,extra=0):
    w = []
    for t in range(d*N//2):
        a = trig_ceiling(d,t,terms)
        if extra:
            a = ceildiv(a*trig_ceiling(d,t,((1,extra),)),S)
        w.append(a)
    return w+w[::-1]

def period(b,E):
    if len(E) == 1:
        d = b**E[0]
        return d,[weights(d,((1,1),))]
    if b == 3 and E in ((1,2),(1,2,3)):
        coeff = (10,17,23) if len(E)==2 else (10,16,22)
        terms = tuple(zip(coeff,(5,3,1)))
        return 9,[weights(9,terms,k) for k in ([0] if len(E)==2 else [1,3,0])]
    result = []
    for j in range(lcm(*E)):
        m = sum(j%e==0 for e in E)
        result.append(weights(b,tuple((1,m-2*k) for k in range(m+1))))
    return b,result

def apply_raw(v,d,w):
    return [sum(w[t]*v[t//d] for t in range(j,d*N,N)) for j in range(N)]

def certify(b,E,rate):
    d,W = period(b,E)
    return verify_cycle(d,W,b,E,rate)

def verify_cycle(d,W,b,E,rate):
    L = len(W)
    assert d**L == b**lcm(*E)
    v = [10**50]*N
    for _ in range(ceildiv(15,L)):
        for w in W:
            raw = apply_raw(v,d,w)
            mx = max(raw)
            v = [ceildiv(a*10**50,mx) for a in raw]
    assert min(v)>0
    u = v
    for w in W:
        u = [ceildiv(a,S*d) for a in apply_raw(u,d,w)]
    h = max(ceildiv(T*a,a0) for a,a0 in zip(u,v))
    assert all(T*a<=h*a0 for a,a0 in zip(u,v))
    assert h**Q*d**(rate*L)<T**Q,(b,E,h,rate)
    return {"root":b,"exponents":E,"rate_numerator":rate,"transfer_numerator":h}

def options(b):
    low,high,cand = MENU[b]
    assert b**high <= 256 < b**(high+1)
    yield (),0,Fraction(0)
    for k in range(1,high-low+2):
        for G in combinations(range(low,high+1),k):
            d = b**G[0]
            if d>16:
                continue
            c = max(rate for E,rate in cand.items() if set(E)<=set(G))
            ds = tuple(b**j for j in G)
            sig = sum((Fraction(1,d-1) for d in ds),
                      Fraction(b,(b-1)*(b**(high+1)-1)))
            yield ds,c,sig

def classify():
    raw = [list(options(b)) for b in MENU]
    D = lcm(100*Q,*(s.denominator for opts in raw for ds,c,s in opts))
    data = [[(ds,c,s.numerator*(D//s.denominator)) for ds,c,s in opts]
            for opts in raw]
    exceptional = set()
    leaf_count = 0
    def visit(i,ds,c,s):
        nonlocal leaf_count
        if c >= Q:
            return
        if i == len(data):
            leaf_count += 1
            rem = Q-c
            if s+(18 if rem<850 else 52)*rem*(D//(100*Q)) >= D:
                exceptional.add(tuple(sorted(ds)))
            return
        for a,b,r in data[i]:
            visit(i+1,ds+a,c+b,s+r)
    visit(0,(),0,0)
    minimal = [a for a in exceptional if not any(set(b)<set(a) for b in exceptional)]
    assert sorted(minimal) == [(3,4,6),(3,4,7)],sorted(exceptional)
    return dict(leaves=leaf_count,exceptional=sorted(exceptional))


MODULI = (2,3,7)
C = [2,F(121,50),3,F(7,2),F(9,2),6,7,9,10,11,12,13,14,15]

def partitions(n, size, cap=14):
    if size==0:
        if n==0:
            yield []
        return
    for a in range(min(n,cap),0,-1):
        for tail in partitions(n-a,size-1,a):
            yield [a]+tail

def slice_bound(groups, p, dependency=None):
    n = sum(groups)
    rank = len(groups)-int(dependency is not None)
    counts = defaultdict(int)
    maxima = [0]*(n+1)
    for chosen in product(*(range(g+1) for g in groups)):
        t = sum(chosen)
        if dependency:
            column = tuple((x+chosen[-1]*y)%p for x,y in zip(chosen,dependency))
        else:
            column = tuple(x%p for x in chosen)
        counts[t,column] += prod(comb(g,a) for g,a in zip(groups,chosen))
        maxima[t] = max(maxima[t],counts[t,column])
    return F(sum(maxima), 2**(n-rank))

def slice_checks():
    records=[]
    for r in range(1,7):
        ratios=[slice_bound(g,p) for g in partitions(14,r+1) for p in MODULI]
        assert max(ratios) <= C[r]
        rec={"r":r,"independent_cases":len(ratios),"max":str(max(ratios))}
        if r in (3,4):
            dep=[1,1,-1]+[0]*(r-2)
            extras=[]
            for i in range(r+2):
                for p in MODULI:
                    g=[1]*(r+2)
                    g[i]=3
                    extras.append(slice_bound(g,p,dep))
            assert max(extras)<=C[r]
            rec.update({"extra_cases":len(extras),"extra_max":str(max(extras))})
        records.append(rec)
    return records

def higher_ranks():
    q = F(2131, 2000)
    assert F(103, 100) < F(213, 200) < q < F(16, 15)
    zeta = 1 - F(15, 16)*q
    assert zeta == F(35, 32000) and 4*zeta > F(1, 1000)
    assert 3**63092 < 2**100000 and 7**35620 < 2**100000
    assert 63092 + 50000 + 35620 > 148710
    for last, sigma in [(6, F(31, 30)), (7, F(1))]:
        assert sum(F(1, b-1) for b in (3,4,last)) == sigma
    cs = [2, F(121,50), 3, F(7,2), F(9,2), 6, 7, 9, 10, 11, 12, 13, 14, 15, 21, 21]
    for r, C in enumerate(cs):
        u = F(2**(1+r), C)
        assert u.numerator**14871 >= u.denominator**14871 * 2**(10000*r)
        if r:
            assert u.numerator**14871 > u.denominator**14871 * 2**(10000*r)
    t = [4] + [1]*13 + [4]
    assert sum(t)==21
    for i in range(17):
        assert sum(c * t[i-j] for j, c in enumerate((1,2,1)) if 0<=i-j<=14) >= 4
    return True


def power_ceiling(c, p, q):
    target = c**p
    scale = S**(p-q)
    low, high = -1, S
    while high-low > 1:
        m = (high+low)//2
        if m**q * scale >= target:
            high = m
        else:
            low = m
    return high

def higher_powers():
    # Rates for |cos pi x|^(213/200) at each individual radix.
    rates = {3:4125, 4:3477, 6:2593, 7:2403}
    rows = []
    for d,r in rates.items():
        w = weights(d,((1,1),))
        c = [power_ceiling(x,213,200) for x in w]
        rows.append(verify_cycle(d,[c],d,(1,),r))
    assert rates[3]+rates[4]+min(rates[6],rates[7])>Q
    return rows

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable Python assertions for the certificate.")
    rows = [certify(b,E,c) for b,(_,_,cand) in MENU.items() for E,c in cand.items()]
    print(json.dumps(dict(mesh=N,weight_denominator=S,transfer_denominator=T,
                      rate_denominator=Q,rows=rows,**classify(),
                      exponent='213/200',higher_powers=higher_powers(),
                      slices=slice_checks(),rank_checks=higher_ranks()),indent=2))
