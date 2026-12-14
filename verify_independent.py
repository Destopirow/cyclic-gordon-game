"""Independent regression using absolute positions and literal move legality."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

def original_lengths(n):
    @lru_cache(None)
    def search(q, used, visited):
        res=0
        for d in range(1,n):
            w=(q+d)%n
            if (1<<d)&used or (1<<w)&visited:
                continue
            res|=search(w,used|(1<<d),visited|(1<<w))
        return res or (1<<used.bit_count())
    mask=search(0,0,1)
    return {k for k in range(n) if (mask>>k)&1}

special={1:{0},3:{1},5:{3},7:{4,5}}
for n in range(1,12):
    allowed=special.get(n,set(range(n//2,n-n%2)))
    assert original_lengths(n)==allowed,(n,original_lengths(n),allowed)

def affine_counterexamples(p):
    fails=0
    for u,c in product(range(p),repeat=2):
        b=(u+c)%p
        if b in {0,1,p-1}:
            continue
        z=(b+1)%p
        pre={0,1,z}
        fail=False
        for d in range(1,p):
            w=(z+d)%p
            if d in (1,b) or w in pre:
                continue
            reply=(u*d+c)%p
            if reply in (0,1,b,d) or (w+reply)%p in pre|{w}:
                fail=True
                break
        assert fail,(p,u,c)
        fails+=1
    assert fails==p*(p-3)

for p in (5,7,11,13,17,19,23,29,31,37,41,43):
    affine_counterexamples(p)

def endgame(p,r):
    @lru_cache(None)
    def grundy(curr,D,A):
        options=0
        for d in D:
            q=(curr+d)%p
            if q in A:
                g=grundy(q,tuple(x for x in D if x!=d),
                           tuple(x for x in A if x!=q))
                options|=1<<g
        k=0
        while options&(1<<k):
            k+=1
        return k
    total=Counter()
    for D in combinations(range(1,p),r):
        prev_start=sum(D)%p
        for A in combinations((z for z in range(1,p) if z!=prev_start),r):
            total[grundy(0,D,A)]+=1
    return tuple(total[j] for j in range(r+1))

assert endgame(7,4)==(30,45,18,12,0)
assert endgame(11,4)==(10220,10610,7020,290,0)
print("PASS: independent absolute-position regression, orders 1–11; affine primes 5–43; all abstract r=4 states at p=7,11.")
