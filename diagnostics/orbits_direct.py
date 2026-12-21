"""Check the generating-function arithmetic using tuple exponents.

After a complete run, compare all terms in the Burnside sums for the
123 parents against the integer encoding, and the final orbit counts
against the explicit graph catalogue. This check shares the group action
and its cycle decomposition with audit/test/burnside.py.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys,json
import numpy as np
if not __debug__:
    raise RuntimeError('Enable assertions.')
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'audit/test'))
import burnside as ref

@lru_cache(None)
def direct(cycles):
    # Work in the ordinary multivariate monomial basis, truncating each
    # variable at its required exponent. Include singleton stars explicitly.
    perm=[]
    target=[]
    blocks=[]
    for size,degree in cycles:
        vertices=list(range(len(perm),len(perm)+size))
        perm.extend(vertices[1:]+vertices[:1])
        blocks.append(vertices)
        target.append(degree)
    P={(0,)*len(target):1}
    n=len(perm)
    for size,multiplicity in ((2,1),(3,2),(2,2),(1,2)):
        remaining=set(combinations(range(n),size))
        while remaining:
            start=min(remaining)
            edge=start
            count=[0]*n
            while True:
                remaining.remove(edge)
                for j in edge:count[j]+=1
                edge=tuple(sorted(perm[j] for j in edge))
                if edge==start:break
            power=[]
            for block in blocks:
                p=count[block[0]]
                assert all(count[j]==p for j in block)
                power.append(p)
            output=defaultdict(int)
            # Earlier entries in P are never updated during this product.
            for exponents,weight in P.items():
                output[exponents]+=weight
                for mult in range(1,multiplicity+1):
                    new=[]
                    for j,limit in enumerate(target):
                        degree=exponents[j]+mult*power[j]
                        if degree>limit:break
                        new.append(degree)
                    else:
                        output[tuple(new)]+=weight
            P=output
    return P[tuple(target)]

def main():
    d=root/'cross/intermediate'
    if not (d/'parents.json').is_file():
        raise SystemExit('Run the full verification first.')
    rows=json.loads((d/'parents.json').read_text(encoding='utf8'))
    assert len(rows)==123
    seen=set()
    total=group_size=0
    for i,row in enumerate(rows):
        c,H,S=ref.canonical(*row)
        assert (c,H,S) not in seen
        seen.add((c,H,S))
        group=ref.action(c,H,S)
        residual=tuple(3-h.bit_count()for h in S)
        terms=0
        for g in group:
            key=ref.cycles(g,residual)
            value=direct(key)
            assert value==ref.fixed(key),(i,g,value,ref.fixed(key))
            terms+=value
            group_size+=1
        quotient,remainder=divmod(terms,len(group))
        assert remainder==0
        with np.load(d/('%03d.npz'%i),allow_pickle=False)as ar:
            assert quotient==len(ar['E'])
        total+=quotient
    assert (group_size,direct.cache_info().currsize,total)==(479,95,930449)
    print('PASS explicit singleton factors and tuple exponents: 123 parents, 479 group elements, 95 cycle types, 930449 orbits.')

if __name__=='__main__':
    main()
