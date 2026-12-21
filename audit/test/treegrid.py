"""All Fourier coefficients of the cubic tree, including zeros, proved equal.

True coordinates: (gamma1, 4 beta1, gamma2, 4 beta2, gamma3).
There are 30 spins at depth three. Relevant mixers act on 14 and 6 spins.
The density and the ket and bra factors of the mixers have denominator
2^(30+28+12) = 2^70. Reflection makes K_ZY = K_YZ. The components commute
with the simultaneous bit flip, so that only powers of exp(4 i beta) occur.
The real ZZ, YY correlations are even and ZY is odd under reversal of all
angles. Their Fourier coefficients are respectively real and purely imaginary.
Hence evaluating i at a square root of -1 preserves the scalar congruences.
Entry magnitudes are bounded by 1 by the operator norm and Fourier inversion.
We choose a grid larger than the full a priori support in every variable.
The prime product exceeds 2*2^70. This gives a deterministic identity check,
not a random polynomial test or a numerical match at the reference angle.
"""
from pathlib import Path
dest=Path(__file__).resolve().parent
root=dest.parents[1]
work=dest/'build'
work.mkdir(exist_ok=True)
import numpy as np, json, ctypes as C, math, os, subprocess, time
assert __debug__
grid=(60,15,28,7,9)
bw=(29,7,13,3,4)
primes=[(268434181,2),(268429141,2),(268417801,13)]
def runner(p):
    name=work/('tree_'+str(p)+('.dll'if os.name=='nt'else'.so'))
    cc=os.environ.get('CC','cc')
    prefix=[cc]+(['cc']if os.path.splitext(cc)[0].lower().endswith('zig')else[])
    subprocess.run(prefix+['-std=c11','-O3','-fPIC','-UNDEBUG','-shared','-DP='+str(p),
                str(dest/'treegrid.c'),'-o',str(name)],check=True)
    fn=C.CDLL(str(name)).trees
    fn.argtypes=[C.c_void_p]*5+[C.c_uint32,C.c_void_p]; fn.restype=None
    return fn
def parse():
    def lab(q):return (root/q/'treedata'/'fourier_d3p3.json').read_bytes()
    h=lab('tree')
    t=json.loads(h)
    assert t['denpow']==56 and [len(a)for a in t['F']]==[1208,69120,277660]
    data=np.zeros(grid+(3,),np.int64)
    for j,a in enumerate(t['F']):
        for (x,b,y,c,z),value in a:
            assert b%2==c%2==0 and 0<abs(value)<=2**56
            w=(x,b//2,y,c//2,z)
            assert all(abs(i)<=k for i,k in zip(w,bw)) and data[w+(j,)]==0
            data[w+(j,)]=value
    return data
def solve(p,base,stored):
    assert p<2**28 and all(p%j for j in range(2,math.isqrt(p)+1))
    roots=[];L=[]
    for i,n in enumerate(grid):
        d=4 if i in (1,3) else 1
        assert (p-1)%(n*d)==0
        a=pow(base,(p-1)//(n*d),p)
        v=np.array([pow(a,j,p)for j in range(n)],np.uint32)
        r=pow(a,d,p)
        assert len({pow(r,k,p) for k in range(n)})==n and pow(r,n,p)==1
        roots.append(v)
        L.append(np.array([[pow(r,i*j,p)for j in range(n)] for i in range(n)],np.int64))
    I=pow(base,(p-1)//4,p);assert I**2%p==p-1
    out=np.zeros(stored.shape,np.uint32)
    tic=time.perf_counter()
    runner(p)(*(r.ctypes.data for r in roots),I,out.ctypes.data)
    print('direct histories',p,math.prod(grid),'points elapsed',round(time.perf_counter()-tic,2),flush=True)
    A=(stored%p)*pow(2,-56,p)%p
    A[...,1]=(A[...,1]*I)%p
    assert 60*(p-1)**2<2**63
    for n,T in zip(grid,L):
        assert n==A.shape[0]
        A=((T@A.reshape(n,-1))%p).reshape(A.shape)
        A=np.moveaxis(A,0,-1)
    A=np.moveaxis(A,0,-1)
    if not np.array_equal(A,out):
        k=np.unravel_index(np.argmax(A!=out),A.shape)
        raise RuntimeError((k,A[k],out[k]))
    print('agreement',p,out.size,'entries',round(time.perf_counter()-tic,2),'seconds',flush=True)
if __name__=='__main__':
    assert len(set(p for p,_ in primes))==3 and math.prod(p for p,_ in primes)>2**71
    assert all(2*b<n for b,n in zip(bw,grid))
    z=parse()
    for p,r in primes:solve(p,r,z)
    print('PASS tree Fourier identity. Slots',z.size,'nonzero',np.count_nonzero(z),'primes',len(primes))
