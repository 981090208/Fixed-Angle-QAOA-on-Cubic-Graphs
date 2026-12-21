"""Exact depth-two MaxCut local histograms on any simple cubic graph.
Only the standard library is needed to count graph types.
"""
from itertools import combinations,permutations,product
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import json
DATA=Path(__file__).resolve().parent/'motifdata'
def ray(c):
    a=tuple(range(2,2+c));b=tuple(range(2+c,4));d=tuple(range(4,6-c))
    return a,b,d
def ends(c):
    common,left,right=ray(c)
    return ((0,1),)+tuple((i,j) for i,vals in enumerate([common+left,common+right]) for j in vals)
@lru_cache(None)
def orbit(c):
    common,left,right=ray(c)
    return [x+y+z for u,v in ((left,right),(right,left)) for x,y,z in product(permutations(common),permutations(u),permutations(v))]
def code(i,j):return (1<<(i-2))+(1<<(j-2))
def members(mask):return [i+2 for i in range(4) if (mask>>i)&1]
@lru_cache(None)
def permute(c):
    return [[sum(1<<(perm[j]-2) for j in range(4-c) if (v>>j)&1) for v in range(1<<(4-c))] for perm in orbit(c)]
def family(c,core,periphery):
    for row in permute(c):
        yield c,tuple(sorted(row[j] for j in core)),tuple(sorted(row[k] for k in periphery))
def canon(c,core,peri):return min(family(c,core,peri))
def left_over(c,core):
    budget=[2-int(k<c) for k in range(4-c)]
    for a in core:
        for j in members(a):budget[j-2]-=1
    return tuple(budget)
def partitions(deg,low=1):
    if min(deg)<0:return
    if sum(deg)==0:
        yield ();return
    for a in range(low,1<<len(deg)):
        if a.bit_count()>3:continue
        new=tuple(r-((a>>k)&1) for k,r in enumerate(deg))
        if min(new)<0:continue
        for tail in partitions(new,a):yield (a,)+tail
@lru_cache(None)
def catalogue():
    keys=set()
    for c in [0,1,2]:
        nonroots=list(range(2,6-c))
        edges=[code(i,j) for i,j in combinations(nonroots,2)]
        for j in range(1<<len(edges)):
            core=tuple(v for i,v in enumerate(edges) if (j>>i)&1)
            for ext in partitions(left_over(c,core)):keys.add(canon(c,core,ext))
    return tuple(sorted(keys))
@lru_cache(None)
def lookup():
    ids={}
    for i,t in enumerate(catalogue()):
        for item in family(*t):
            assert item not in ids or ids[item]==i
            ids[item]=i
    return ids
def unpack(t):
    c,a,b=t;s=6-c
    return s+len(b),[tuple(e) for e in ends(c)]+[tuple(members(h)) for h in a]+[(i,j+s) for j,v in enumerate(b) for i in members(v)]
def chord(adj,i,j):
    c=adj[i]&adj[j]
    r=list(c)+[t for t in adj[i] if t!=j and t not in c]+[t for t in adj[j] if t!=i and t not in c]
    q={v:1<<k for k,v in enumerate(r)}
    inner=[];out={}
    for k in r:
        u=q[k]
        for v in adj[k]:
            if v==i or v==j:continue
            h=q.get(v)
            if h is None:out[v]=out.get(v,0)+u
            elif u<h:inner.append(u+h)
    return lookup()[len(c),tuple(sorted(inner)),tuple(sorted(out.values()))]
