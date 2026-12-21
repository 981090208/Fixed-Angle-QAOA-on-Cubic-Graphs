"""A separate implementation of the local checks.
The integer circuit evaluator is in strict.py and qint.c."""
import os,sys,subprocess,ctypes as ct,json,time,math
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
from itertools import product,permutations,combinations,combinations_with_replacement
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import numpy as np
home=Path(__file__).resolve().parent
folder=home/'intermediate'
def build(cc):
    file=home/('dcross.dll' if os.name=='nt'else'dcross.so')
    if cc:
        command=[cc]+(['cc']if Path(cc).stem.lower()=='zig'else[])
        command+=['-O3','-std=c11','-fPIC','-shared','-ftrapv','counter.c','-o',file.name]
        subprocess.run(command,cwd=home,check=True)
    lib=ct.CDLL(str(file))
    I,V=ct.c_int,ct.c_void_p
    lib.exterior.argtypes=[I,I,V,V,V,V];lib.exterior.restype=None
    lib.scan.argtypes=[I,I,V,I,V,I,V,V,I,V,V];lib.scan.restype=I
    return lib
def ptr(x):
    assert x.flags.c_contiguous
    return x.ctypes.data
def relabel(x,q):return sum(1<<j for i,j in enumerate(q)if x>>i&1)
def mask(ids):return sum(1<<i for i in ids)
def members(c):return [i for i in range(c.bit_length()) if c>>i&1]
def choose(seq,n):return list(combinations(seq,n))
# Fill an entire bottom layer by first exhausting the unsatisfied vertex
# at the start of the list. Handle ordinary edges and exterior stars in
# one recursion. Repeated stars allowed, ordinary edges are simple.
def possibilities(d):
    live=tuple(i for i in range(1,len(d))if d[i])
    sub=[x for j in range(3)for x in combinations(live,j)]
    for k in range(d[0]+1):
        for direct in combinations(live,k):
            for group in combinations_with_replacement(sub,d[0]-k):
                r=list(d)
                for u in direct:r[u]-=1
                for s in group:
                    for u in s:r[u]-=1
                if min(r)>=0:yield r[1:],direct,group
def all_extensions(d):
    if not d:
        yield (),();return
    for v,t,g in possibilities(d):
        for x,y in all_extensions(v):
            yield (tuple(1+(1<<u)for u in t)+tuple(j<<1 for j in x),
                   tuple(1+mask(s)for s in g)+tuple(j<<1 for j in y))
@lru_cache(None)
def count(d):
    if not d:return 1
    return sum(count(tuple(sorted((j for j in v if j>0),reverse=True)))for v,_,_ in possibilities(d))
def root_masks(c):
    x=(1<<2)-1
    return x,mask(list(range(c))+list(range(2,4-c)))
@lru_cache(None)
def actions(c):
    x,y=root_masks(c)
    return [q for q in permutations(range(4-c))if {relabel(x,q),relabel(y,q)}=={x,y}]
def rename(c,E,S,q):
    return (c,tuple(sorted(relabel(j,q)for j in E)),tuple(sorted(relabel(j,q)for j in S)))
def encode(c,E,S):
    v=1+c
    for xs in (E,S):
        v*=16
        for j in xs:v=16*v+j
    return v
def parents(p):
    allkeys=set();lab={}
    for c in range(3):
        for a,b in all_extensions(tuple(1 if j<c else 2 for j in range(4-c))):
            z=min(rename(c,a,b,q) for q in actions(c))
            allkeys.add(z)
    cl=sorted(allkeys)
    for i,(c,E,S) in enumerate(cl):
        for q in actions(c):
            a=encode(*rename(c,E,S,q))
            assert lab.setdefault(a,p[i])==p[i]
    check=json.loads((folder/'parents.json').read_text())
    assert len(cl)==123 and json.loads(json.dumps(cl))==check
    return cl,np.array(sorted(lab),np.uint64),np.array([lab[k]for k in sorted(lab)],np.int32)
def induced(c,E,S):
    A=set()
    for q in actions(c):
        if rename(c,E,S,q)!=(c,E,S):continue
        groups=[tuple(j for j,s in enumerate(S)if s==relabel(t,q))for t in S]
        for cand in product(*groups):
            if len(set(cand))==len(cand):A.add(cand)
    assert A
    return sorted(A)
def edges(K,w):
    E=[(i,j)for i,j in combinations(range(K),2)if w>>(8*i+j)&1]
    assert sum(1<<(8*i+j)for i,j in E)==w
    return E
def header(q,H):
    return sum(1<<(8*min(q[i],q[j])+max(q[i],q[j]))for i,j in H)
@lru_cache(None)
def remap(q):return np.array([relabel(j,q)for j in range(1<<len(q))],np.uint8)
def coverage(H,E,G,seen):
    keys=[header(q,H)for q in G];m=min(keys)
    assert m not in seen;seen.add(m)
    stab=[q for q,x in zip(G,keys)if x==header(range(len(G[0])),H)]
    # Canonical outer multiset under the stabilizer of H. Ties count
    # the whole stabilizer of E. Invalid or duplicate sets are rejected.
    assert np.max(np.unpackbits(E[:,:,None],axis=2).sum(axis=2))<=3
    def word(Z):
        p=np.sort(Z,axis=1).view('>u8').astype(np.uint64)
        return p[:,0],p[:,1]
    a,b=word(E);x=a.copy();y=b.copy();ties=np.zeros(len(a),np.int32)
    for q in stab:
        c,d=word(remap(q)[E])
        ties+=((a==c)&(b==d))
        y=np.where(c<x,d,np.where(c==x,np.minimum(y,d),y))
        x=np.minimum(x,c)
    assert np.all(ties>0)and np.all(len(G)%ties==0)
    assert len(set(zip(x,y)))==len(a)
    return int(np.sum(len(G)//ties,dtype=np.int64))
def basegraph(c,E,S):
    a=6-c
    e=[(0,1)]
    for v,x in enumerate(root_masks(c)):
        e.extend((v,j+2)for j in members(x))
    e.extend(tuple(2+i for i in members(v))for v in E)
    e.extend((j+2,a+i)for i,x in enumerate(S)for j in members(x))
    return a,len(S),e
def matrix(n,t):
    U=np.array([[1.]],complex)
    b=np.array([[math.cos(t),-1j*math.sin(t)],[-1j*math.sin(t),math.cos(t)]])
    for _ in range(n):U=np.kron(U,b)
    return U
def cut(n,edges):
    bits=np.arange(1<<n,dtype=np.int32)
    return sum((bits>>i ^ bits>>j)&1 for i,j in edges) if edges else np.zeros(len(bits),np.int32)
def forward(a,b,e,g,m):
    # Forward amplitudes from every initial shell configuration x.
    # At the second cost layer one may condition on the shell bits z.
    # All subsequent mixing outside A cancels in the expectation.
    A=1<<a;B=1<<b;sign=1-2*cut(a,[(0,1)])
    table=cut(a+b,e).reshape(B,A)
    edge=cut(a,[(i,j)for i,j in e if min(i,j)<2])
    layer1=matrix(a,m[0])@np.exp(-1j*g[0]*table.T)/math.sqrt(A)
    outer=matrix(b,m[0])
    left=(matrix(a,m[2])*np.exp(-1j*g[2]*edge)[None,:])@matrix(a,m[1])
    Q=np.zeros((B,B),complex);mass=np.zeros_like(Q)
    for j in range(0,B,8):
        R=(left@(np.exp(-1j*g[1]*table[j:j+8,:,None])*layer1[None,:,:]))*outer[j:j+8,None,:]
        R=R.reshape(-1,B)
        mass+=R.conj().T@R
        Q+=R.conj().T@(R*np.tile(sign,len(R)//A)[:,None])
    assert np.max(abs(mass-np.eye(B)))<3.e-13
    return Q/B
@lru_cache(None)
def outerinfo(b,g):
    # Group external phases by a signed bit difference. Retain both signs.
    bits=(np.arange(1<<b)[:,None]>>np.arange(b))&1
    diff=bits[:,None,:]-bits[None,:,:]
    key=((diff+1)@(3**np.arange(b))).ravel().astype(np.int64)
    all_d=(np.arange(3**b)[:,None]//(3**np.arange(b)))%3-1
    return key,np.ascontiguousarray(np.cos(g*(bits@all_d.T)),dtype=np.float64)
def run(cc):
    st=time.monotonic();lib=build(cc)
    setup=json.loads((folder/'parameters.json').read_text())
    assert setup['six']==165 and setup['scale']==100000
    g,m=[[z*math.atan(float(Fraction(w)))for w in q]for q,z in zip(setup['angle'],(2,1))]
    classes,keys,vals=parents(setup['rows'])
    total=raw=blocks=bi=0;err=0.;worst=(1.,-1)
    counts=[]
    for j,cfg in enumerate(classes):
        a,b,e=basegraph(*cfg)
        G=induced(*cfg);seen=set();size=0
        Q=forward(a,b,e,g,m)
        kk,C=outerinfo(b,g[0])
        with np.load(folder/('%03d.npz'%j)) as z:
            H,E,P,cost,pot,c,rad=[z[k]for k in ['H','E','ptr','d','potential','c','rad']]
        N=len(E)
        assert len(P)==len(H)+1 and P[0]==0 and P[-1]==N and E.dtype==np.uint8 and E.shape==(N,16)
        assert int(rad)==60*4**a*2**b+4
        D=np.empty(N,np.int32);M=np.empty_like(D);out=np.empty(N,np.float64)
        for h,p,q in zip(H,P[:-1],P[1:]):
            assert p<q
            pairs=edges(b,int(h));star=E[p:q]
            size+=coverage(pairs,star,G,seen)
            es=np.array(e+[(x+a,y+a)for x,y in pairs],np.int32)
            check=lib.scan(a,b,ptr(es),len(es),ptr(star),q-p,ptr(keys),ptr(vals),len(keys),ptr(D[p:q]),ptr(M[p:q]))
            assert not check,(j,p,check)
            ph=np.exp(-1j*g[0]*cut(b,pairs))
            coeff=(Q*ph[None,:]*ph.conj()[:,None]).real.ravel()
            w=np.bincount(kk,weights=coeff,minlength=3**b)
            assert len(w)==C.shape[1]
            lib.exterior(len(w),q-p,ptr(w),ptr(C),ptr(star),ptr(out[p:q]))
        demand=tuple(3-s.bit_count()for s in cfg[2])
        assert count(demand)==size,(j,count(demand),size)
        assert np.array_equal(D,cost),(j,'weighted cut',np.flatnonzero(D!=cost)[:4])
        assert np.array_equal(M,pot),(j,'potential',np.flatnonzero(M!=pot)[:4])
        dev=float(np.max(abs(out-c.astype(float)/(1<<50))))
        assert dev<=float(rad)/(1<<50) and dev<1.e-9,(j,'score',dev)
        val=.5*(1-out)+D/200-M/100000
        if j==0:val[0]=10.
        if j==122:val[-1]=10.
        worst=min(worst,(float(val.min()),total+int(val.argmin())))
        counts.append([j,N,size,len(H),int((D==0).sum()),dev])
        bi+=int((D==0).sum());raw+=size;blocks+=len(H);total+=N;err=max(dev,err)
        if j%10==0:print(j,'verified types',total,'max discrepancy',err,'elapsed',round(time.monotonic()-st,2),flush=True)
    assert (total,raw,blocks,bi)==(930449,76999584,6288,7307)
    assert worst[1]==929606 and worst[0]>.79377
    report=dict(total=total,raw=raw,blocks=blocks,local_bipartite=bi,max_err_correlator=err,
                minimum=worst[0],argmin=worst[1])
    print(report,flush=True);report['parents']=counts
    (home/'second_report.json').write_text(json.dumps(report,indent=1))
    print("PASS")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    run(sys.argv[1]if len(sys.argv)>1 else None)
