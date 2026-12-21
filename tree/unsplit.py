"""Independent cross-check: recompute all tree correlation coefficients
without imposing even mixer frequencies or discarding any odd frequencies.
Use all five raw frequencies, single centered indexing, and an independent
time-pair message construction. The 128-bit products are from polyconv.c.
The full replay runs this after generating the tree polynomial.
"""
from common import *
sys.path.insert(0,str(root.parent))
from qaoa_conv import kernel
# weights: frequency 2*beta, integral numerator, common denominator 4.
trans={ (0,0):[(0,2),(1,1),(-1,1)],
        (1,0):[(1,-1),(-1,1)],
        (0,1):[(1,1),(-1,-1)],
        (1,1):[(0,2),(1,-1),(-1,-1)] }
shape=(11,13,29,29,61)
def loc(z):
    f,g,h,u,v=z
    return f+61*(g+29*(h+29*(u+13*v)))
def product_dict(x,y):
    # Accumulate explicit Python integers before allocating the packed array.
    ans={}
    for k,a in x.items():
        for j,b in y.items():
            index=k+j
            ans[index]=ans.get(index,0)+a*b
    return {k:v for k,v in ans.items() if v}
def add_scaled(t,x,b,s=1):
    if s:
        for k,u in x.items():
            index=b+k
            t[index]=t.get(index,0)+s*u
def phaseval(a,b):
    # exp[-i gamma (cut_forward-cut_backward)]
    t=[]
    for (f,g),(v,w) in zip(a,b):t.append((g^w)-(f^v))
    return loc((t[0],0,t[1] if len(t)>1 else 0,0,t[2] if len(t)>2 else 0))
def on_site(h):
    p={0:1}
    for j,((f,g),(v,w)) in enumerate(zip(h,h[1:])):
        q=loc((0,1,0,0,0)) if j==0 else loc((0,0,0,1,0))
        p=product_dict(p,{z*q:c for z,c in trans[(f^v,g^w)]})
    return p
def branch():
    msg={():{0:1}}
    for r in range(1,4):
        t=list(product(list(product(range(2),repeat=2)),repeat=r))
        K={}
        for a in t:
            if a[-1][0]!=a[-1][1]:continue
            m=msg[a[:-1]]
            K[a]=product_dict(product_dict(m,m),on_site(a))
        msg={}
        for b in t:
            d={}
            for a,p in K.items():add_scaled(d,p,phaseval(a,b))
            msg[b]={k:v for k,v in d.items() if v}
    return {b:product_dict(product_dict(y,y),on_site(b)) for b,y in msg.items()}
def endweight(ab,k):
    f,g=ab[-1]
    if f^g!=k:return 0
    return 1-2*f
def array(p):
    v=[(k,t) for k,t in p.items() if t]
    v.sort()
    return np.array(v,dtype=np.int64).reshape(-1,2)
def run():
    assert __debug__ and sys.byteorder=='little'
    tic=perf_counter()
    ref=jread(FOLDER/'fourier_d3p3.json');assert ref['denpow']==56
    K=branch()
    total=sum(len(p) for p in K.values())
    assert len(K)==64 and total==594736, (len(K),total)
    assert all(type(j) is int and type(t) is int and t for p in K.values() for j,t in p.items())
    print('raw branches',len(K),total,flush=True)
    addconv=kernel(root)
    N=math.prod(shape);a0=N//2
    # One side includes 14 tree edge phases in the first round, 6 in
    # the second, 2 in the third and 7,3 mixers. Central edge adds 1 per phase.
    # Thus sums fit [-29,29], [-14,14], [-13,13], [-6,6], [-5,5].
    for slot,(i,j) in enumerate(((0,0),(0,1),(1,1))):
        buf=np.zeros((N,2),np.uint64)
        bound=0
        for a,p in K.items():
            s=endweight(a,i)*(-1 if i==j==1 else 1)
            if not s:continue
            q={}
            for b,h in K.items():add_scaled(q,h,phaseval(a,b),s*endweight(b,j))
            U=array(p);V=array(q)
            if not len(U) or not len(V):continue
            assert int(U[0,0])+int(V[0,0])>=-a0 and int(U[-1,0])+int(V[-1,0])<=a0
            bound+=sum(abs(t) for t in p.values())*sum(abs(t) for t in q.values())
            assert bound<1<<126
            addconv(U,V,buf,a0)
        count=int(np.count_nonzero(np.any(buf,1)))
        print('slot',slot,'terms',count,'elapsed',round(perf_counter()-tic,2),flush=True)
        assert count==len(ref['F'][slot])==(1208,69120,277660)[slot]
        for f,u in ref['F'][slot]:
            assert len(f)==5 and all(type(p) is int and abs(p)<=b for p,b in zip(f,(29,14,13,6,5)))
            idx=a0+loc(f)
            assert 0 <= idx < N and u != 0
            t=int.from_bytes(buf[idx].tobytes(),'little',signed=True)
            assert t==u*(1<<(70-ref['denpow'])),(slot,f,t,u)
            buf[idx]=0
        assert not np.any(buf)
        del buf
    print('PASS: unrestricted convolution agrees on all 347,988 nonzero coefficients and all zeros',flush=True)
if __name__=='__main__':run()
