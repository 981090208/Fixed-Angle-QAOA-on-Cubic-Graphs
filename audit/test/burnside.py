"""Count all rooted types by Burnside's lemma, independent of the archive.
Python standard library only. With --match also compare every parent count
to the verification archive's exported enumeration (requires NumPy).
A new outer vertex is its set of neighbours in the old boundary; equal sets
may repeat. The action on the boundary determines everything on the stars.
"""
from itertools import permutations,combinations,product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import sys,time,os,json
assert __debug__
def rename(rows,perm):
    moved=[]
    for a in rows:
        value=0
        for i,j in enumerate(perm):
            if (a>>i)&1:value|=1<<j
        moved.append(value)
    return tuple(sorted(moved))
def base(c):
    # Distinct first neighbours and their unordered attachment to root ends.
    n=4-c
    l=3;r=sum(1<<i for i in tuple(range(c))+tuple(range(2,n)))
    group=[p for p in permutations(range(n))if rename((l,r),p)==tuple(sorted((l,r)))]
    degrees=tuple(1 if i<c else 2 for i in range(n))
    assert len(group)==(8,2,2)[c]
    return group,degrees
def canonical(c,H,S):
    return min((c,rename(H,p),rename(S,p)) for p in base(c)[0])
def parents(c):
    group,goal=base(c);n=len(goal)
    # Exhaust subsets of internal pairs and multiplicities of outer stars.
    # No duplicates of an internal edge are permitted.
    masks=[a for a in range(1,1<<n)if a.bit_count()==2]
    v=[a for a in range(1,1<<n)if 1<=a.bit_count()<=3]
    def stars(h,d,k,prefix):
        if not any(d):
            yield canonical(c,h,prefix)
            return
        for j in range(k,len(v)):
            y=tuple(x-(v[j]>>i&1)for i,x in enumerate(d))
            if min(y)>=0:yield from stars(h,y,j,prefix+(v[j],))
    for b in range(1<<len(masks)):
        h=tuple(a for j,a in enumerate(masks)if b>>j&1)
        y=tuple(x-sum(a>>i&1 for a in h)for i,x in enumerate(goal))
        if min(y)>=0:yield from stars(h,y,0,())
def action(c,H,S):
    answer=set()
    for p in base(c)[0]:
        if rename(H,p)!=H or rename(S,p)!=S:continue
        # Extend p by every bijection within each fibre of equal masks.
        choices=[]
        for x in sorted(set(S)):
            y=rename((x,),p)[0]
            positions=[i for i,v in enumerate(S)if v==x]
            images=[i for i,v in enumerate(S)if v==y]
            assert len(positions)==len(images)
            choices.append([list(zip(positions,h))for h in permutations(images)])
        for which in product(*choices):
            g=[None]*len(S)
            for block in which:
                for u,v in block:g[u]=v
            assert sorted(g)==list(range(len(S)))
            answer.add(tuple(g))
    assert tuple(range(len(S)))in answer
    return answer
def cycles(g,resid):
    # Fixed-point counts depend only on cycle lengths and residual degrees.
    left=set(range(len(g)));L=[]
    while left:
        i=min(left);j=i;k=0
        while j in left:
            assert resid[j]==resid[i]
            left.remove(j);j=g[j];k+=1
        assert j==i
        L.append((k,resid[i]))
    return tuple(sorted(L))
@lru_cache(None)
def fixed(ctype):
    # For every orbit of internal pairs include (1 + x^v).
    # For every orbit of possible outer stars include (1 - x^v)^(-1).
    # v counts incidences with the boundary, constant on each vertex cycle.
    # Select the coefficient of the required residual degrees.  Singletons
    # fill *every* remaining deficit uniquely, hence count all lower powers
    # before those singleton factors are multiplied in.
    g=[];reps=[];goal=[]
    for n,r in ctype:
        j=len(g);reps.append(j);goal.append(r)
        g.extend(j+(i+1)%n for i in range(n))
    # Pack each exponent in one octal digit. Every retained exponent is
    # between zero and its target (at most two). Each added orbit contributes
    # at most the target, so candidate digits are at most four with no carry.
    # For h = candidate, capacity-h has digits (4 + target - candidate).
    # No borrow is possible. Bit 2 in every digit is set exactly when all
    # candidate exponents fit, including on cycles with zero residual degree.
    assert all(0<=r<=2 for r in goal)
    places=[1<<(3*j) for j in range(len(goal))]
    guard=4*sum(places)
    capacity=guard+sum(r*w for r,w in zip(goal,places,strict=True))
    n=len(g);f={0:1}
    for size,outer in ((2,False),(2,True),(3,True)):
        todo=set(combinations(range(n),size))
        while todo:
            s=min(todo);a=s;v=[0]*n
            while a in todo:
                todo.remove(a)
                for j in a:v[j]+=1
                a=tuple(sorted(g[j]for j in a))
            assert a==s and all(v[g[j]]==v[j]for j in range(n))
            d=tuple(v[j]for j in reps)
            lim=min(goal[j]//x for j,x in enumerate(d)if x)
            lim=min(2 if outer else 1,lim)
            if lim==0:continue
            step=sum(x*w for x,w in zip(d,places,strict=True))
            assert step>0 and all(lim*x<=r for x,r in zip(d,goal,strict=True))
            y=f.copy()
            for u in range(1,lim+1):
                delta=u*step
                for key,weight in f.items():
                    candidate=key+delta
                    if ((capacity-candidate)&guard)==guard:
                        y[candidate]=y.get(candidate,0)+weight
            f=y
    return sum(f.values())
def count():
    allrows={};gsize=Counter();start=time.perf_counter()
    for c in range(3):
        raw=number=0;par=set(parents(c))
        for row in sorted(par):
            d=tuple(3-h.bit_count()for h in row[2])
            group=action(*row);gsize[len(group)]+=1
            ident=tuple(range(len(d)))
            raw+=fixed(cycles(ident,d))
            s=sum(fixed(cycles(g,d))for g in group)
            assert s%len(group)==0
            allrows[row]=s//len(group)
            number+=allrows[row]
        assert number==[928979,1463,7][c]
        print('common neighbours',c,'parents',len(par),'extensions',raw,'orbits',number)
    labeled=sum(fixed(cycles(tuple(range(len(S))),tuple(3-h.bit_count()for h in S)))for c,H,S in allrows)
    print('totals',len(allrows),labeled,sum(allrows.values()),'group orders',dict(gsize),'seconds',round(time.perf_counter()-start,3))
    assert (len(allrows),labeled,sum(allrows.values()))==(123,76999584,930449)
    return allrows
if __name__=='__main__':
    rows=count()
    if '--match' in sys.argv:
        import numpy as np
        root=Path(os.environ.get('QAOA_CHECK',Path(__file__).resolve().parents[2]))
        d=root/'cross'/'intermediate'
        catalogue=json.loads((d/'parents.json').read_text())
        assert len(catalogue)==len(rows)==123
        for i,row in enumerate(catalogue):
            key=canonical(*row)
            with np.load(d/('%03d.npz'%i))as z:assert rows.pop(key)==len(z['E'])
        assert not rows
        print('All 123 orbit counts agree with the archive.')
    print('PASS Burnside count of rooted cubic neighbourhoods.')
