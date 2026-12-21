"""Depth-3 edge histograms for simple cubic graphs. Independent counts by
orbit-stabilizer and labeled extension counts.
"""
from common import *
from motifs import *
import numpy as np
import ctypes as ct
import os
from time import perf_counter
from functools import lru_cache
import math
BASE=DATA.parent
DIR=BASE/'cones3'
I,P=ct.c_int,ct.c_void_p
lib=ct.CDLL(str(BASE/('cone3.dll' if os.name=='nt' else 'cone3.so')))
lib.outer.argtypes=[I,I,P,P,I,P,P];lib.outer.restype=I
def ptr(x):return x.ctypes.data
def autset(i):
    c,k,h=catalogue()[i];z=defaultdict(list)
    for j,t in enumerate(h):z[t].append(j)
    keys=list(z)
    q=set()
    for perm in permute(c):
        if tuple(sorted(perm[v] for v in k))!=k:continue
        if tuple(sorted(perm[v] for v in h))!=h:continue
        for views in product(*[tuple(permutations(z[perm[v]])) for v in keys]):
            p=[0]*len(h)
            for v,ys in zip(keys,views):
                for j,l in zip(z[v],ys):p[j]=l
            q.add(tuple(p))
    return sorted(q,key=lambda t:(sum(i!=j for i,j in enumerate(t)),t))
def pos(i,j):
    i,j=min(i,j),max(i,j)
    return 1<<(i*8+j)
@lru_cache(None)
def pairs(k):return list(combinations(range(k),2))
@lru_cache(None)
def raw(ds):
    # Direct accumulation keeps the traversal order of inside(ds) but avoids
    # creating and resuming a recursive chain of generators for every mask.
    a=[];d=list(ds)
    def visit(i,word):
        while i<len(d) and not d[i]:i+=1
        if i==len(d):
            a.append(word)
            return
        tail=[j for j in range(i+1,len(d)) if d[j]]
        for num in range(min(len(tail),d[i])+1):
            for chosen in combinations(tail,num):
                u=word
                for j in chosen:d[j]-=1;u|=1<<(8*i+j)
                visit(i+1,u)
                for j in chosen:d[j]+=1
    visit(0,0)
    return np.array(a,np.uint64)
@lru_cache(None)
def maskmap(g):
    return np.array([sum(((m>>i)&1)<<j for i,j in enumerate(g)) for m in range(256)],np.uint8)
def reduction(d,G):
    H=raw(d);k=len(d)
    keys=np.arange(len(H))
    for g in G[1:]:
        z=H[keys];t=np.zeros_like(z)
        for i,j in pairs(k):t+=((z>>(8*i+j))&1)*pos(g[i],g[j])
        keys=keys[z<=t]
    C=H[keys]
    stab=[[G[0]] for _ in C]
    for g in G[1:]:
        t=np.zeros_like(C)
        for i,j in pairs(k):t+=((C>>(8*i+j))&1)*pos(g[i],g[j])
        for n in np.flatnonzero(t==C):stab[n].append(g)
    assert sum(len(G)//len(J) for J in stab)==len(H)
    return C,stab
def edges(k,code):
    return [(i,j) for i,j in pairs(k) if int(code)&pos(i,j)]
def unpack3(i,code,masks):
    h=catalogue()[i];n,E=unpack(h);b=6-h[0];k=n-b
    E=E+[(x+b,y+b) for x,y in edges(k,code)]
    for m in masks:
        if not m:break
        E.extend((n,j+b) for j in range(k) if int(m)&(1<<j))
        n+=1
    return n,E
def inside(r):
    p=next((i for i,s in enumerate(r) if s),None)
    if p is None:
        yield ();return
    for num in range(r[p]+1):
        for nxt in combinations([j for j in range(p+1,len(r)) if r[j]],num):
            v=list(r);v[p]=0
            for j in nxt:v[j]-=1
            for tail in inside(v):
                yield tuple((p+4,j+4) for j in nxt)+tail
@lru_cache(None)
def hyper(ds):
    if not ds:return 1
    # First positive coordinate has one or two pending incidences. Choose two
    # subsets of 0, 1 or 2 other points (equal subsets may be chosen twice).
    k=ds[0];d=ds[1:];a=list(range(len(d)))
    b=[tuple(c) for r in range(3) for c in combinations(a,r)]
    m=0
    for i,L in enumerate(b):
        for R in b[i:] if k==2 else [()]:
            v=[w-(j in L)-(j in R) for j,w in enumerate(d)]
            if not v or min(v)>=0:m+=hyper(tuple(sorted((w for w in v if w),reverse=True)))
    return m
def gen(i,buffer):
    h=catalogue()[i];b=6-h[0];k=len(h[-1]);d=tuple(3-x.bit_count() for x in h[-1])
    G=autset(i);C,stab=reduction(d,G)
    x=0;count=0;z0=[];checks=np.zeros(2,np.uint64);idx=[0]
    for a,group in zip(C,stab):
        m,E=unpack3(i,a,());ed=np.asarray(E,np.uint8)
        degree=Counter(t for e in E for t in e)
        deg=np.array([3-degree[b+j] for j in range(k)],np.uint8)
        A=np.stack([maskmap(g) for g in group])
        n=lib.outer(k,len(A),ptr(A),ptr(deg),len(buffer),ptr(buffer),ptr(checks))
        assert n>0 and checks[0]==checks[1] and int(checks[0])==hyper(tuple(sorted((int(v) for v in deg if v),reverse=True))),(h,a,n,checks)
        count+=int(checks[0])*(len(G)//len(group))
        z0.append(buffer[:n].copy());x+=n;idx.append(x)
    return dict(core=C,ext=np.vstack(z0),index=np.asarray(idx,np.int64),raw=np.array([count],np.int64),id=np.array([i],np.int64))
