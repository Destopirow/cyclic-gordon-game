#!/usr/bin/env python3
"""Stratify abstract normalized Gordon endgames by subset-sum equalities."""
from collections import defaultdict, Counter
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, product
from math import gcd, factorial, comb
import argparse

def canon(w):
    g=reduce(gcd,w,0)
    if not g: return None
    sign=1 if next(a for a in w if a)>0 else -1
    return tuple(sign*a//g for a in w)

def wedge2(a,b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in combinations(range(len(a)),2))

def det3(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) -
            a[1]*(b[0]*c[2]-b[2]*c[0]) +
            a[2]*(b[0]*c[1]-b[1]*c[0]))

def minors3(a,b,c):
    return tuple(det3(*(tuple(d[i] for i in I) for d in (a,b,c)))
                 for I in combinations(range(len(a)),3))

def dot(a,b):return sum(x*y for x,y in zip(a,b))

def flats(r):
    normals=tuple(sorted(set(canon(w) for w in product(range(-1,2),repeat=r))-{None}))
    idx={w:1<<i for i,w in enumerate(normals)}
    all_sets={0:0, (1<<len(normals))-1:r}
    for w in normals:
        all_sets[idx[w]]=1
    if r>=3:
        planes={}
        for a,b in combinations(normals,2):
            planes.setdefault(canon(wedge2(a,b)),(a,b))
        for a,b in planes.values():
            mask=sum(idx[c] for c in normals if not any(minors3(a,b,c)))
            assert mask not in all_sets
            all_sets[mask]=2
    if r==4:
        hyperplanes={}
        for a,b,c in combinations(normals,3):
            d=tuple(y*(-1)**i for i,y in enumerate(reversed(minors3(a,b,c))))
            if canon(d) is not None:
                hyperplanes[canon(d)]=d
        for d in hyperplanes:
            mask=sum(idx[c] for c in normals if dot(c,d)==0)
            assert mask not in all_sets
            all_sets[mask]=3
    # Exclude axis and equal-coordinate directions.
    units=[tuple(int(i==j) for i in range(r)) for j in range(r)]
    no=sum(idx[w] for w in set(units+[canon(tuple(x-y for x,y in zip(a,b)))
                                      for a,b in combinations(units,2)]))
    return idx,all_sets,no

def strata(all_sets,r):
    counts={}
    for mask,depth in sorted(all_sets.items(),key=lambda x:-x[1]):
        cost=[0]*(r+1)
        cost[r-depth]=1
        for larger,cs in counts.items():
            if not mask & ~larger:
                for i,c in enumerate(cs):cost[i]-=c
        counts[mask]=cost
    return counts

def mex(vals):
    m=0
    while vals>>m&1:
        m+=1
    return m

def coefficients(r,labels):
    n=1<<r
    avail=sorted(set(labels)-{0})
    m=len(avail)
    assert avail==[1<<j for j in range(m)]
    stats=Counter()
    def g(taken,free):
        options=0
        rem=n-1-taken
        while rem:
            s=rem&(-rem);rem^=s
            b=labels[taken|s]
            if b&free:
                options |= 1<<g(taken|s,free^b)
        return mex(options)
    for k in range(min(r,m)+1):
        for mask in combinations(avail,k):
            stats[(k,g(0,sum(mask)))]+=1
    return m,stats

def label_layout(r,mask,idx):
    n=1<<r
    labels=[]
    labels_rep=[]
    banned=[0,n-1]
    def eq(a,b):
        w=canon(tuple((a>>i&1)-(b>>i&1) for i in range(r)))
        return w is None or bool(idx[w]&mask)
    for a in range(n):
        if any(eq(a,b) for b in banned):
            labels.append(0)
        else:
            for j,b in enumerate(labels_rep):
                if eq(a,b):
                    labels.append(1<<j)
                    break
            else:
                labels.append(1<<len(labels_rep))
                labels_rep.append(a)
    return tuple(labels), 1 if eq(0,n-1) else 2

def pmul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def pb(n,k):
    p=[F(1,factorial(k))]
    for i in range(k):
        p=pmul(p,[-n-i,1])
    return p

def representation(p):
    a=[]
    for e,x in enumerate(p):
        if x:
            a.append(f"{x}*p^{e}")
    return " + ".join(a) or "0"

def evalp(p,x):
    return sum(k*x**i for i,k in enumerate(p))

def exact(r,emit=True):
    idx,regions,no=flats(r)
    if emit: print("r =",r, "normals =",len(idx),"flats =",dict(sorted(Counter(regions.values()).items())))
    raw=strata(regions,r)
    agg=defaultdict(lambda:[0]*(r+1))
    num=0
    for mask,c in raw.items():
        if mask&no:
            continue
        num+=1
        layout,banned=label_layout(r,mask,idx)
        m,tab=coefficients(r,layout)
        for (k,grundy),multiplicity in tab.items():
            q=agg[(m+banned,r-k,grundy)]
            for i,v in enumerate(c):
                q[i]+=v*multiplicity
    result=defaultdict(lambda:[F(0)]*(2*r+1))
    for (first,k,g),p in agg.items():
        val=pmul(p,pb(first,k))
        for i,x in enumerate(val):
            result[g][i]+=x/factorial(r)
    if emit:
        print("admissible flats =",num)
        for g in sorted(result):
            print("  Grundy",g,":",representation(result[g]))
    return dict(result)

def category_counts(r,p):
    counts=Counter()
    for D in combinations(range(1,p),r):
        s=[sum(D[i] for i in range(r) if x>>i&1)%p for x in range(1<<r)]
        blocked={0,s[-1]}
        av=sorted(set(s)-blocked)
        eps=tuple((0 if x in blocked else 1<<av.index(x)) for x in s)
        m,stats=coefficients(r,eps)
        N=p-len(blocked)-m
        assert N>=0
        for (k,sg),n in stats.items():
            counts[sg]+= (comb(N,r-k) if N>=r-k else 0)*n
    return counts

def verify_minors():
    normal=tuple(flats(4)[0])
    sizes=[set(),set(),set()]
    for a,b in combinations(normal,2):
        sizes[0].update(abs(x) for x in wedge2(a,b) if x)
    for i,a in enumerate(normal):
      for j,b in enumerate(normal[i+1:],i+1):
        for k,c in enumerate(normal[j+1:],j+1):
          mn=minors3(a,b,c)
          sizes[1].update(abs(x) for x in mn if x)
          d=tuple(x*(-1)**j for j,x in enumerate(reversed(mn)))
          sizes[2].update(abs(q) for z in normal[k+1:] if (q:=dot(z,d)))
    assert sizes==[{1,2},{1,2,3,4},{1,2,3,4,5,6,7,8,9,10,12,16}]
    print("Nonzero absolute 2-, 3-, 4-minors:",sizes)

def main():
    verify_minors()
    parser=argparse.ArgumentParser()
    parser.add_argument("--prime",type=int,default=17)
    args=parser.parse_args()
    assert args.prime>=11 and all(args.prime%i for i in range(2,int(args.prime**.5)+1))
    for r in range(1,5):
        ans=exact(r)
        p=args.prime
        observed=category_counts(r,p)
        expected={g:evalp(q,p) for g,q in ans.items()}
        assert observed==expected,(r,p,observed,expected)
        print(f"  direct p={p}: {dict(sorted(observed.items()))}")
if __name__=="__main__":
    main()

