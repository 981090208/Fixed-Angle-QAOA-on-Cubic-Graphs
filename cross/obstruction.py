"""No third-party library. Exact full-state evolution on a bipartite 12-vertex graph."""
from math import gcd
from fractions import Fraction
import json
from pathlib import Path
L,R=[(0,6,7),(2,3,10)],[(1,8,9),(4,5,11)]
edges=[(0,1),(10,11)]+[(u,v) for a,b in (L,R) for u in a for v in b if (u,v)not in ((0,10),(1,11))]
part=set(L[0]+R[1])
assert len(edges)==18 and all((u in part)!=(v in part)for u,v in edges)
assert all(sum(j in e for e in edges)==3 for j in range(12))
def prod(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c
def alpha(x,k):
    a,b=x;c,d=k
    return a*c+b*d,b*c-a*d
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def cut(x,e):
    u,v=e
    return ((x>>u)^(x>>v))&1
n=1<<12
cost=[sum(cut(x,e)for e in edges)for x in range(n)]
v=[(1,0)]*n
norm=n
for r,s in zip([214115475,421851979,506068104],[697357376,494910459,240132393]):
    a,b=r,10**9
    z=(b*b-a*a,-2*a*b)
    h=[(1,0)]
    for j in range(18):h.append(prod(h[-1],z))
    den=b*b+a*a
    g=[(x*den**(18-j),y*den**(18-j))for j,(x,y) in enumerate(h)]
    v=[prod(x,g[c])for x,c in zip(v,cost)]
    norm*=den**36
    for k in range(12):
        for i in range(n):
            if (i>>k)&1:continue
            j=i+(1<<k)
            xx,yy=v[i],v[j]
            v[i]=plus(prod((b,0),xx),prod((0,-s),yy))
            v[j]=plus(prod((b,0),yy),prod((0,-s),xx))
        norm*=b*b+s*s
    assert sum(x*x+y*y for x,y in v)==norm
masses=[x*x+y*y for x,y in v]
probs=[Fraction(sum(m for j,m in enumerate(masses)if cut(j,e)),norm)for e in edges]
average=sum(probs)/len(probs)
assert probs[0]==probs[1]
assert Fraction('0.62667190')<probs[0]<Fraction('0.62667192') and average>Fraction('0.79239843')
res={'edges':edges,'cut_part':sorted(part),'scale':10**15,
     'edge_floors':[int(t*10**15)for t in probs],'mean_floor':int(average*10**15)}
print(res)
print('PASS integer bipartite example')
(Path(__file__).resolve().parent/'witness.json').write_text(json.dumps(res,indent=1))
