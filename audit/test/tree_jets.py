"""Differentiate the gates of the tree contraction before summing histories.

Compare the value and all partial derivatives through order three (84 rational
numbers) against the Fourier calculation. Derivatives are taken with respect to
phi=(gamma1,4 beta1,...); each term of order k is scaled by 4**k throughout.
The direct recursion uses no coefficient tables or chart data.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product,combinations_with_replacement,permutations
from math import comb,prod
from fractions import Fraction as Q
import json,sys,os
tr3=tuple(map(Q,'.214115475 .697357376 .421851979 .494910459 .506068104 .240132393'.split()))
root=Path(__file__).resolve().parents[2]
from stationary import dense
import derivatives as ex
PAIRS=tuple(product((0,1),repeat=2))
def rot(x,k):
    a,b=x
    return ((a,b),(-b,a),(-a,-b),(b,-a))[k%4]
@lru_cache(None)
def joint(u,v):
    s=tuple(sorted(u+v))
    # Unnormalized derivatives obey the product rule with binomial factors.
    return s,prod(comb(s.count(j),u.count(j)) for j in set(u)&set(v))
def add(items):
    ans={}
    for p in items:
        for k,(x,y) in p.items():
            a,b=ans.get(k,(0,0));ans[k]=a+x,b+y
    return {k:v for k,v in ans.items() if v!=(0,0)}
def times(u,v):
    out={}
    for a,(p,q) in u.items():
        for b,(r,s) in v.items():
            if len(a)+len(b)>3:continue
            key,n=joint(a,b)
            x,y=out.get(key,(0,0))
            out[key]=x+n*(p*r-q*s),y+n*(p*s+q*r)
    return {k:z for k,z in out.items() if z!=(0,0)}
def scale(t):
    return t.numerator**2+t.denominator**2
@lru_cache(None)
def cost(j,delta):
    # One edge contributes e^{-i gamma delta}. Use the same denominator for
    # delta=-1,0,1. The fixed denominator does not vary under differentiation.
    t=tr3[2*j];p,q=t.numerator,t.denominator
    assert delta in (-1,0,1)
    z=(q*q-p*p,-2*delta*q*p) if delta else (q*q+p*p,0)
    return {(2*j,)*k:tuple(a*(-4*delta)**k for a in rot(z,k)) for k in range(4) if delta or not k}
@lru_cache(None)
def mix(j,u,v):
    t=tr3[2*j+1];p,q=t.numerator,t.denominator
    def gate(x,y,bra):
        out={}
        for k in range(4):
            c,s=rot((q,p),k)
            out[(2*j+1,)*k]=(c,0) if x==y else (0,s if bra else -s)
        return out
    return times(gate(u[0],v[0],False),gate(u[1],v[1],True))
def observable(pair):
    # <bra| Z cos(2 beta_3)+Y sin(2 beta_3) |ket>.
    t=tr3[-1];p,q=t.numerator,t.denominator
    u,v=pair;sign=1-2*u;out={}
    for k in range(4):
        a,b=rot((q*q-p*p,2*q*p),k)
        out[(5,)*k]=(sign*a*2**k,0) if u==v else (0,sign*b*2**k)
    return out
def couple(L,den,r):
    # Contract ket/bra pairs one time coordinate at a time.
    for j in range(r):
        def field(s):
            x,y=s[j]
            for u,v in PAIRS:
                k=s[:j]+((u,v),)+s[j+1:]
                if k in L:yield times(cost(j,(x^u)-(y^v)),L[k])
        L={s:add(field(s)) for s in product(PAIRS,repeat=r)}
        den*=scale(tr3[2*j])
    return L,den
def onsite(L,ld,r,root_edge=False):
    out={}
    for s in product(PAIRS,repeat=r):
        if not root_edge and s[-1][0]!=s[-1][1]:continue
        # Tracing a branch shortens its children by one time slice. The
        # root keeps the full history of each child through the final cost.
        a=L[s if root_edge else s[:-1]]
        a=times(a,a)
        for j in range(r-1):a=times(a,mix(j,s[j],s[j+1]))
        if root_edge:a=times(a,observable(s[-1]))
        out[s]=a
    den=2*ld**2*prod(scale(tr3[2*j+1])for j in range(r-1))
    if root_edge:den*=scale(tr3[5])
    return out,den
def direct():
    L={():{():(1,0)}};ld=1
    for r in range(1,4):
        W,d=onsite(L,ld,r)
        L,ld=couple(W,d,r)
        for s in product(((0,0),(1,1)),repeat=r):assert L[s]=={():(ld,0)}
    U,ud=onsite(L,ld,3,True)
    B,bd=couple(U,ud,3)
    J=add(times(U[s],B[s])for s in U)
    assert all(v[1]==0 for v in J.values())
    cut={}
    for k in range(4):
        for s in combinations_with_replacement(range(6),k):
            cut[s]=(int(k==0)-Q(J.get(s,(0,0))[0],ud*bd*4**k))/2
    assert len(cut)==84
    return cut
def determinant(H):
    n=len(H);ans=0
    for p in permutations(range(n)):
        inv=sum(a>b for k,a in enumerate(p)for b in p[k+1:])
        ans+=(-1)**inv*prod(H[i][x]for i,x in enumerate(p))
    return ans
def check_inverse(H):
    # Sylvester criterion and inverse row sums by determinants of cofactors.
    dets=[determinant([r[:k] for r in H[:k]]) for k in range(1,7)]
    assert all(d*(-1)**j>0 for j,d in enumerate(dets,1))
    adj=[[determinant([row[:i]+row[i+1:] for k,row in enumerate(H) if k!=j])*(-1)**(i+j)
        for j in range(6)]for i in range(6)]
    val=max(sum(map(abs,r)) for r in adj)/abs(dets[-1])
    assert val<22
    return val
def run(directory):
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise RuntimeError('Use assertions.')
    jets=direct()
    G=max(abs(jets[j,])for j in range(6))
    H=[[jets[tuple(sorted((j,k)))] for k in range(6)]for j in range(6)]
    cubic=max(sum(abs(jets[tuple(sorted((i,j,k)))])for j,k in product(range(6),repeat=2))for i in range(6))
    print('Tree cut fraction from differentiated histories',float(jets[()]))
    assert Q('.7923984287635127')<jets[()]<Q('.79239843')
    assert G<Q('1e-8') and cubic<12,(float(G),float(cubic))
    print('Gate derivatives. Gradient maximum and third-derivative norm',float(G),float(cubic),flush=True)
    inv=check_inverse(H)
    print('Alternating signs of leading minors. Inverse row norm from cofactors',float(inv),flush=True)
    table=directory/'tree/treedata/fourier_d3p3.json'
    V,d=dense(json.loads(table.read_bytes()))
    coords=[ex.roots(v,k%2==1) for k,v in enumerate(tr3)]
    T=ex.derivatives(V,d,coords)
    for j,w in jets.items():assert w==T(*j),('derivative mismatch',j)
    print('PASS all 84 derivative values agree exactly, including the full Hessian and third derivatives.')
if __name__=='__main__':run(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root)
