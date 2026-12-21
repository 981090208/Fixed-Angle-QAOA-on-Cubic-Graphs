"""Sparse exact convolution for the cubic regular tree, p=3. Integer-only C kernel."""
from laurent import *
sys.path.insert(0,str(root.parent))
from qaoa_conv import kernel
addconv=kernel(root)
def matrices(t,second=False,odd=0):
    x=np.array(list(t.keys()),np.int64);vals=np.array(list(t.values()),np.int64)
    f=np.empty((len(t),5),np.int64)
    for i in range(5):
        f[:,i]=(x+128)%256-128
        x=(x-f[:,i])//256
    assert not np.any(x) and np.all(np.abs(f).max(0)<=np.array([15,7,7,3,3]))
    assert np.all(f[:,4]%2==(odd if second else 0))
    m=f[:,1]%2+2*(f[:,3]%2)
    # odd frequencies of either beta rotation are absent by global flip symmetry.
    # We retain only interactions whose resulting frequency is even.
    f[:,1::2]=(f[:,1::2]+int(second))//2
    f[:,4]=(f[:,4]-odd*int(second))//2
    ix=f@np.array([1,61*29,61,61*29*15,61*29*15*7])
    z=[]
    for tag in range(4):
        sel=m==tag;j=np.argsort(ix[sel])
        z.append(np.ascontiguousarray(np.stack([ix[sel][j],vals[sel][j]],axis=1)))
    return z
def fastseries(d=3,p=3):
    assert p==3 and d==3 and sys.byteorder=='little'
    ker,sden=side(d,p);den=2*sden
    shape=(5,7,15,29,61)
    N=math.prod(shape);center=N//2
    F=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        A=([1,0,0,-1],[0,1,-1,0])[i];B=([1,0,0,-1],[0,1,-1,0])[j]
        buf=np.zeros((N,2),np.uint64)
        tic=perf_counter();terms=0;bound=0
        for a,h in ker.items():
            if not A[a[-1]]:continue
            scale=A[a[-1]]*(-1 if i==j==1 else 1)
            tmp={}
            for b,u in ker.items():
                if B[b[-1]]:addto(tmp,u,shift(a,b),B[b[-1]]*scale)
            tmp=clean(tmp)
            if not tmp:continue
            bound+=sum(map(abs,h.values()))*sum(map(abs,tmp.values()))
            assert bound<2**126
            L=matrices(h);M=matrices(tmp,True,j-i)
            for e,r in zip(L,M):
                if not e.size or not r.size:continue
                low=int(e[0,0]+r[0,0]+center);high=int(e[-1,0]+r[-1,0]+center)
                assert low>=0 and high<N
                terms+=len(e)*len(r)
                addconv(e,r,buf,center)
        z={}
        for index in np.flatnonzero(np.any(buf,1)):
            e,f,g,h,x=map(int,np.unravel_index(index,shape))
            # Dimensions are odd and the middle entry is frequency zero.
            q=int.from_bytes(buf[index].tobytes(),'little',signed=True)
            z[x-30,2*g-14,h-14,2*f-6,2*(e-2)+(j-i)]=q
        r=math.gcd(*list(z.values()),2**den)
        print('series',i,j,'terms',len(z),'degrees',np.abs(list(z)).max(0),'den',den-r.bit_length()+1,'work',terms,'time',round(perf_counter()-tic,3),flush=True)
        F.append(z)
    g=math.gcd(*[abs(q) for z in F for q in z.values()],2**den)
    return [{e:q//g for e,q in z.items()} for z in F],den-g.bit_length()+1
