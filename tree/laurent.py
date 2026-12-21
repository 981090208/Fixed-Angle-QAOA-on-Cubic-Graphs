"""Construct the exact Fourier series of depth-three edge correlations for
the cubic regular tree with an exact power-of-two denominator."""
from treevalue import *
from collections import defaultdict
# 8 bits per digit, no carries when packing small positive / negative frequencies
def enc(k):return 1<<(8*k)
def dec(h,p):
    out=[]
    for _ in range(2*p-1):
        k=(h+128)%256-128
        out.append(k);h=(h-k)//256
    assert h==0
    return tuple(out)
def multiply(a,b):
    z={}
    for i,t in a.items():
        for j,v in b.items():
            e=i+j;z[e]=z.get(e,0)+t*v
    return {k:v for k,v in z.items() if v}
def addto(out,a,z=0,s=1):
    for k,v in a.items():
        e=k+z
        out[e]=out.get(e,0)+s*v
def clean(f):return {k:v for k,v in f.items() if v}
def flip_p(id,j):
    a=enc(2*j+1)
    return [{0:2,a:1,-a:1},{a:1,-a:-1},{a:-1,-a:1},{0:2,a:-1,-a:-1}][id]
def shift(a,b):return sum(int(phase[i,j])*enc(2*r) for r,(i,j) in enumerate(zip(a,b)))
def side(d=3,p=3):
    msg={():{0:1}};den=0
    for r in range(1,p+2):
        t=min(p,r)
        tracks=list(product(range(4),repeat=t))
        kernel={}
        for v in tracks:
            if r<=p and v[-1] not in (0,3):continue
            h=v if r>p else v[:-1]
            a=msg[h]
            for _ in range(d-2):a=multiply(a,msg[h])
            for j,vj in enumerate(v[:-1]):a=multiply(a,flip_p(vj^v[j+1],j))
            kernel[v]=a
        den=1+2*(t-1)+(d-1)*den
        print('kernel',r,'max frequency count',max(map(len,kernel.values())),sum(map(len,kernel.values())),den,flush=True)
        if r>p:return kernel,den
        msg={}
        for a in tracks:
            z={}
            for v,b in kernel.items():addto(z,b,shift(v,a))
            msg[a]=clean(z)
        print('msg',r,'max frequency count',max(map(len,msg.values())),sum(map(len,msg.values())),flush=True)
def run(d=3,p=3):
    from fastfourier import fastseries
    tic=perf_counter();f,k=fastseries(d,p)
    jwrite(root/'treedata'/('fourier_d%dp%d.json'%(d,p)),dict(d=d,p=p,denpow=k,F=[[[list(e),v] for e,v in sorted(a.items())] for a in f]))
