#!/usr/bin/env python3
"""Independent rule-level witnesses for cyclic spectra and affine obstruction."""
from functools import cache
from itertools import product
from math import isqrt
from sys import argv

def legal(n,steps,terminal=False):
    here=0; seen={0}; used=set()
    for d in steps:
        assert 0<d<n and d not in used
        here=(here+d)%n
        assert here not in seen
        seen.add(here);used.add(d)
    if terminal:
        assert all((here+d)%n in seen for d in range(1,n) if d not in used)
    return here,seen,used

@cache
def graceful(m,s):
    """Only a finite checker; the existence used in the theorem is classical."""
    def visit(x,unseen,unused):
        if not unseen:return ()
        while_mask=unseen
        # Try a large remaining difference first.
        for d in range(m-1,0,-1):
            if not unused>>d&1:continue
            for y in (x+d,x-d):
                if not (0<=y<m and while_mask>>y&1):continue
                q=visit(y,unseen^(1<<y),unused^(1<<d))
                if q is not None:return (y,)+q
        return None
    v=visit(s,(1<<m)-1-(1<<s),(1<<m)-2)
    assert v is not None
    v=(s,)+v
    assert set(v)==set(range(m)) and {abs(a-b) for a,b in zip(v,v[1:])}==set(range(1,m))
    return v

def witness(n,ell):
    if n%2==0 and ell==n-1:
        return tuple((-i if i%2 else i)%n for i in range(1,n))
    m=ell//2
    left=[];right=[]
    if ell%2==0:
        a=min(m,max(2,n-3*m+1)); b=a+m; s=m+1-a
    elif n<=4*m:
        a=max(2,n-3*m); b=a+m+1;s=0;left=[a+m]
    elif n==4*m+1:
        a=m;b=2*m;s=1;right=[1]
    elif n==4*m+2:
        a=m+1;b=2*m+1;s=0;right=[m]
    else:
        assert n==4*m+3
        a=m+1;b=2*m+2;s=1;left=[3*m+3]
    P=graceful(m,s)
    path=[0]+left+[a+x for x in P]+[b+x for x in P[::-1]]+right
    assert len(path)==ell+1 and len(set(path))==len(path) and all(0<=v<n for v in path)
    return tuple((b-a)%n for a,b in zip(path[:0:-1],path[-2::-1]))

def literal_spectrum(n):
    lens=set()
    def visit(z,V,U,k):
        opts=[d for d in range(1,n) if d not in U and (z+d)%n not in V]
        if not opts:lens.add(k)
        for d in opts:
            y=(z+d)%n
            visit(y,V|{y},U|{d},k+1)
    visit(0,{0},set(),0)
    return lens

def affine_check(p):
    def next_steps(z,V,D):
        return [d for d in range(1,p) if d not in D and (z+d)%p not in V]
    tests=0
    for u,c in product(range(p),repeat=2):
        b=(u+c)%p
        if b not in next_steps(1,{0,1},{1}):continue
        z,V,D=legal(p,(1,b))
        W=next_steps(z,V,D)
        assert W
        assert any((u*t+c)%p not in next_steps((z+t)%p,V|{(z+t)%p},D|{t}) for t in W)
        tests+=1
    return tests

def main():
    boundary={1:{0},2:{1},3:{1},4:{2,3},5:{3},6:{3,4,5},7:{4,5},8:{4,5,6,7}}
    for n,expect in boundary.items():assert literal_spectrum(n)==expect
    ncheck=0
    mmax=0
    for n in range(8,31):
        hi=n-1-(n%2)
        for k in range(n//2,hi+1):
            if n==8 or n>=9:
                w=witness(n,k)
                assert len(w)==k
                legal(n,w,True)
                ncheck+=1
                mmax=max(mmax,k//2)
    for n in (9,10,11):
        assert literal_spectrum(n)==set(range(n//2,n-(n%2)))
    primes=[p for p in range(5,54) if all(p%d for d in range(2,isqrt(p)+1))]
    aff=sum(map(affine_check,primes))
    print("PASS: exact literal spectra n≤11,",
          ncheck, "constructive witnesses n≤30, and",aff,
          "affine-rule failures across",len(primes),"small primes.")
if __name__=="__main__":
    main()

