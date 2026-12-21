"""Independent short certificate for the cubic depth-3 fixed angle.
Uses only the 123 two-step labels of motifs.py and ordinary counts of six-cycles.
Each three-step edge-cone is regenerated from its two-step parent. No hash labels,
saved local values, matrix solver, eigensystem or floating point comparisons.
"""
from kernel3 import *
from treevalue import exactscore
from fractions import Fraction as R
import json,sys
from itertools import combinations
from collections import Counter
from functools import lru_cache
@lru_cache(None)
def bits(n):
    return np.arange(1<<n,dtype=np.int32)
@lru_cache(None)
def stars(h):
    a=bits(len(h));d=np.zeros(len(a),dtype=np.int16)
    # Cost of the edges going to one outer vertex with the given incident mask.
    # If sign y is set at that vertex, count the cost of matching signs.
    out=np.zeros((256,len(a)),np.int16)
    for m in range(1,1<<len(h)):
        if m.bit_count()>3:continue
        t=sum(w for j,w in enumerate(h) if m>>j&1)
        q=sum(w*((a>>j)&1) for j,w in enumerate(h) if m>>j&1)
        out[m]=np.minimum(q,t-q)
    return out
def core(n,b,E,cost):
    assert 2<=b<=n<=14 and n-b<=8 and (0,1) in E
    graph=[set() for _ in range(n)]
    for u,v in E:
        assert u!=v and v not in graph[u]
        graph[u].add(v);graph[v].add(u)
    order=lambda x,y:(x,y) if x<y else (y,x)
    M=Counter({(0,1):cost[0]})
    # Each oriented nonbacktracking walk continues in two ways.
    front=[(0,1),(1,0)];extra=[0]*(n-b)
    for depth,w in enumerate(cost[1:],1):
        new=[]
        for v,u in front:
            assert v in graph[u] and len(graph[u])<=3
            for z in graph[u]-{v}:
                M[order(u,z)]+=w
                new.append((u,z))
            if len(graph[u])!=3:
                assert depth==3 and u>=b
                extra[u-b]+=w
        front=new
    outside=sum((3-len(graph[j]))*extra[j-b] for j in range(b,n))
    assert sum(M.values())+outside==sum(x*y for x,y in zip(cost,[1,4,8,16]))<1000
    assert set(M)=={order(i,j) for i,j in E}
    a=bits(n);d=np.zeros(1<<n,dtype=np.int16)
    for (u,v),w in M.items():
        d+=w*(1-(((a>>u)^(a>>v))&1))
    return d.reshape(-1,1<<b).min(1),tuple(extra)

def phenotypes(G,b,U,V):
    # The step-2 label seen from edge U,V. The inner vertices can include
    # at most 2 points in shell B. The only varying part is whether their
    # unfilled incidences meet at the same external site.
    C=G[U]&G[V]
    assert len(G[U])==len(G[V])==3
    pts=list(C)+sorted(G[U]-C-{V})+sorted(G[V]-C-{U})
    rem=[a for a in pts if a>=b and len(G[a])<3]
    assert len(rem)<=2
    both=min([3-len(G[a]) for a in rem]) if len(rem)==2 else 0
    sig=sum(1<<(a-b) for a in rem) if both else 0
    labels=[]
    for t in range(both+1):
        H={s:x.copy() for s,x in G.items()}
        n=len(H)
        for j in range(t):
            for a in rem:H[a].add(n)
            n+=1
        for a in rem:
            for i in range(3-len(H[a])):H[a].add(n);n+=1
        assert all(len(H[a])==3 for a in pts)
        labels.append(chord(H,U,V))
    return sig,labels
def walks(G,b):
    # Sum over the two vertices of the root: a 6-cycle using the root has
    # weight +1 at this vertex, any other 6-cycle through it has weight -2.
    # The opposite vertex of the 6-cycle may be in the third shell.
    const=0;cnt=Counter()
    for u in (0,1):
        paths=[(v,w) for v in G[u] for w in G[v] if w!=u]
        for (v,w),(x,y) in combinations(paths,2):
            A={u,v,w,x,y}
            if len(A)<5:continue
            k=1 if 1-u in (v,x) else -2
            const+=k*len((G[w]&G[y])-A)
            if min(w,y)>=b:cnt[(1<<(w-b))+(1<<(y-b))]+=k
    return const,cnt
def cutlabels(i,z,factors,witness):
    c,_,m=catalogue()[i]
    b,k=6-c,len(m)
    weight=witness['six'];V=np.asarray(witness['rows'],np.int64)
    assert len(V)==123 and max(abs(v) for v in witness['rows'])<100000 and weight==165
    C=np.empty(len(z['ext']),np.int64);R0=C.copy()
    assert z['index'][0]==0 and z['index'][-1]==len(z['ext'])
    for j,H in enumerate(z['core']):
        n,E=unpack3(i,H,())
        assert n==b+k
        G={t:set() for t in range(n)}
        for u,v in E:G[u].add(v);G[v].add(u)
        assert chord(G,0,1)==i
        cost,external=core(n,b,E,factors)
        W=stars(external)
        a,end=map(int,z['index'][j:j+2]);Z=z['ext'][a:end]
        assert a<end and Z.max()<(1<<k)
        assert all(len(G[t])==3 for t in range(b))
        for d in range(k):assert np.all(((Z>>d)&1).sum(1)==3-len(G[b+d]))
        for it in range(0,len(Z),1024):
            flags=Z[it:it+1024]
            ans=np.broadcast_to(cost,(len(flags),len(cost))).copy()
            for col in flags.T:
                if np.any(col!=0):ans+=W[col]
            C[a+it:a+it+len(flags)]=ans.min(1)
        memo={0:np.zeros(len(Z),np.int64)}
        def share(sig):
            if sig not in memo:memo[sig]=((Z&sig)==sig).sum(1)
            return memo[sig]
        pre,t=walks(G,b)
        A=R0[a:end];A[:]=4*V[i]+weight*pre
        for key,value in t.items():
            if value:A+=weight*value*share(key)
        for u in (0,1):
            for v in G[u]-{1-u}:
                sig,row=phenotypes(G,b,u,v)
                A-=V[row][share(sig)]
    return C,R0
def four(params):
    # Full K4 state, no quotient by complement and no trigonometry.
    # Normalisation is tracked as the squared denominator of the amplitudes.
    z=list(range(16)); states=[(1,0) for _ in z];den=16
    costs=[t.bit_count()*(4-t.bit_count()) for t in z]
    for g,b in zip(*params):
        a,m=g.numerator,g.denominator
        c,s,h=m*m-a*a,-2*m*a,m*m+a*a
        for j in range(4):
            states=[(c*x-s*y,s*x+c*y) if k>j else (h*x,h*y)
                    for (x,y),k in zip(states,costs)]
            den*=h*h
        p,q=b.numerator,b.denominator
        for j in range(4):
            states=[(q*x+p*states[t^(1<<j)][1],q*y-p*states[t^(1<<j)][0])
                    for t,(x,y) in enumerate(states)]
            den*=p*p+q*q
    f=[x*x+y*y for x,y in states]
    assert sum(f)==den
    return R(sum(a*c for a,c in zip(f,costs)),6*den)
def girth_example():
    # Bipartite witness for attaining equality.
    shifts=((0,0,0),(0,1,5),(0,8,2))
    G=[set() for _ in range(126)]
    for i,row in enumerate(shifts):
        for a in range(21):
            u=21*i+a
            for j,b in enumerate(row):
                v=63+21*j+(a+b)%21
                G[u].add(v);G[v].add(u)
    assert all(len(t)==3 for t in G)
    g=999
    for r in range(126):
        d={r:0};parent={r:-1};queue=[r]
        for v in queue:
            for w in G[v]:
                if w not in d:
                    d[w]=d[v]+1;parent[w]=v;queue.append(w)
                elif w!=parent[v] and v!=parent[w]:
                    g=min(g,1+d[w]+d[v])
        assert len(d)==126
    assert g==10
    print('bipartite witness: 126 vertices, 189 edges, girth',g,flush=True)
def verify():
    assert __debug__
    girth_example()
    with open(FOLDER/'fixedp3.json',encoding='utf8') as f:obj=json.load(f)
    params=treeparam()
    assert fixed(obj['angle'])==params and obj['scale']==100000
    assert all(type(u)==int for u in [*obj['rows'],obj['six']])
    buf=np.zeros((1000000,16),np.uint8);track=0;t=perf_counter();total=0;nc=0
    cuts=[];tax=[];scores=[];rads=[]
    for i in range(123):
        z=gen(i,buf)
        h=z['ext'];assert h.shape[1]==16
        # Every mask is a valid nonempty neighbor list, zero denotes padding.
        assert np.all(np.unpackbits(h[:,:,None],axis=2).sum(2)<=3)
        assert np.all((h[:,1:]==0)|(h[:,:-1]!=0))
        x,r=cutlabels(i,z,(16,8,4,1),obj)
        cuts.append(x);tax.append(r);total+=int(z['raw'][0]);nc+=len(z['core'])
        if i==0:
            n,E=unpack3(i,z['core'][0],h[0])
            assert n==30 and len(E)==29
        if i==122:
            assert len(h)==1
            n,E=unpack3(i,z['core'][0],h[0])
            assert n==4 and len(E)==6
        y,e=compute(i,params,z)
        scores.append(y);rads.append(np.full(len(y),e,np.int64))
    u,p,y,e=map(np.concatenate,(cuts,tax,scores,rads))
    assert len(y)==len(u)==len(p)==len(e)==930449 and total==76999584
    assert p[0]==p[-1]==0 and u[0]==0 and u[-1]==30
    print('enumerated',nc,'cores',len(u),'outer types',total,'extensions',flush=True)
    # For each edge use (S-y-e)/(2S)+u/200-p/100000 as a strict lower bound.
    values=[(int(S-r-d)*10**10)//(2*S) for r,d in zip(y,e)]
    v=np.asarray(values,np.int64)+u*50000000-p*100000
    print('min outside tree and K4',v[1:-1].min(),'at',1+v[1:-1].argmin(),'bipartite',sum(u==0),'seconds',round(perf_counter()-t,3),flush=True)
    assert v[1:-1].min()>=79377*100000
    tree=exactscore(3,*params);k4=four(params)
    assert R('.7923984287635127')<=tree<R('.7923984287635129')
    assert R('.6209086021482988')<=k4<R('.6209086021482991')
    for j,x in [(0,tree),(-1,k4)]:
        assert abs(1-2*x-R(int(y[j]),S))<=R(int(e[j]),S)
    print('exact rational tree, K4, offset (floors times 10^16)',*[int(v*10**16) for v in [tree,k4,3*(tree-k4)]],flush=True)
    assert values[-1]>62090*100000 and tree>R('.79239842876351')
    assert R('.514469')<3*(tree-k4)<R('.514470')
    assert 3*(tree-k4-R('.00120'))>R('.510')
    assert R('.79377')-R('.00120')>R('.79239843')+R('.00017')
    assert 3*(R('.79239843')-R('.62090')+R('.00120'))<R('.519')
    print('all tests passed',flush=True)
if __name__=='__main__':verify()
