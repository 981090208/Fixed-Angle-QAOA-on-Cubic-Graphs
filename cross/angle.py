"""Second check of the continuous tree bounds.
Read the Fourier coefficients, the reference angles and the subdivision paths.
Usage from the archive root: python cross/angle.py tree gcc"""
from pathlib import Path
import os,sys,math,time,json,itertools,subprocess,hashlib,ctypes as ct
from math import comb
from functools import lru_cache
from fractions import Fraction as R
from collections import defaultdict
import numpy as np
here=Path(__file__).resolve().parent
Q=1<<59
dims=(51,15,25,7,9)
seq=(4,3,2,0,1)
options=((1,),(-2,-1,1,2),(-1,1),(-2,-1,1,2),(-1,1))
t0=R('0.79239842876351')
t1=R('0.79239843')
maxdev=R(3,2500)
def compiler(cc):
    file=here/('angle.dll'if os.name=='nt'else'angle.so')
    if cc:
        call=[cc]+(['cc'] if Path(cc).stem.lower()=='zig'else[])
        subprocess.run(call+['-std=c11','-fPIC','-shared','-O3','-UNDEBUG','-ftrapv','angle.c','-o',file.name],cwd=here,check=True)
    z=ct.CDLL(str(file))
    i,v=ct.c_int,ct.c_void_p
    z.fourier.argtypes=[i,i,v,v,v,v];z.fourier.restype=None
    z.halfcube.argtypes=[i,i,v,v,v];z.halfcube.restype=None
    z.covers.argtypes=[i,v,ct.c_int64];z.covers.restype=i
    return z
def ptr(a):
    assert a.dtype==np.int64 and a.flags.c_contiguous
    return a.ctypes.data
def mul(a,b):
    x,y=a;u,v=b
    return (x*u-y*v,x*v+y*u)
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def pw(a,k):
    z=(1,0)
    for _ in range(k):z=mul(z,a)
    return z
def half_trig(t):
    x=t.numerator; y=t.denominator
    return ((y*y-x*x,2*x*y),y*y+x*x)
def coords(theta):
    g,b=theta
    assert all(0<t<1 for t in g+b)
    w=lambda t:(1-t*t)/(2*t)
    assert all(0<w(t)<1 for t in b[:2])
    x=[g[0],w(b[0]),g[1],w(b[1]),g[2]]
    z,d=half_trig(b[2]);y,k=mul(z,z)
    return x,(R(y,d*d),R(k,d*d))
def reference(theta,order):
    g,b=theta
    L=[half_trig(g[0]),half_trig(b[0]),half_trig(g[1]),half_trig(b[1]),half_trig(g[2])]
    for i in [1,3]:
        z,d=L[i];L[i]=(mul(z,z),d*d)
    numer={};den=1
    for k in order:
        z,d=L[k];n=dims[k]//2
        den*=d**n
        num=[]
        for j in range(-n,n+1):
            v=pw(z if j>=0 else(z[0],-z[1]),abs(j))
            num.append(mul(v,(d**(n-abs(j)),0)))
        numer[k]=num
    return numer,den
def prepare(f,theta):
    assert (f['d'],f['p'],f['denpow'])==(3,3,56)
    tab=np.zeros(dims+(3,2),dtype=np.int64)
    order=(3,4,1,2,0)
    num,den=reference(theta,order);K=[]
    for j,line in enumerate(f['F']):
        t={}
        for k,u in line:
            assert type(u)is int and k[1]%2==k[3]%2==0
            key=tuple(a//(2 if i%2 else 1)+dims[i]//2 for i,a in enumerate(k))
            assert all(0<=x<n for x,n in zip(key,dims))and key not in t
            channel=int(j==1)
            t[key]=(0,u)if channel else(u,0)
            tab[key+(j,channel)]=u*(Q>>56)
        # Independent exact rational evaluation, contract one coordinate at a time.
        for i in order:
            a=defaultdict(lambda:(0,0))
            for key,value in t.items():
                k=key[:i]+(-1,)+key[i+1:]
                a[k]=plus(a[k],mul(value,num[i][key[i]]))
            t=a
        (x,y),=t.values();assert y==0
        K.append(R(x,den<<56))
    (c,s),d=half_trig(theta[1][-1])
    r=(1-(c*c*K[0]+2*c*s*K[1]+s*s*K[2])/(d*d))/2
    assert t1>r>=R('0.7923984287635127')>t0
    lo=int(r*10**20)
    print('witness F exact floor 1e20',lo,flush=True)
    return tab,lo
@lru_cache(None)
def matrix(n,region):
    b=n//2
    full=[]
    # coefficient of z^j in (1+(1+i)z)^(b+k) (1+(1-i)z)^(b-k)
    p=[pw((1,1),k)for k in range(n)]
    pm=[pw((1,-1),k)for k in range(n)]
    for j in range(n):
        row=[]
        for k in range(-b,b+1):
            x,y=0,0
            for h in range(max(0,j-b+k),min(j,b+k)+1):
                c=comb(b+k,h)*comb(b-k,j-h)
                u,v=mul(p[h],pm[j-h])
                x+=c*u;y+=c*v
            if abs(region)==2 and k%2:x,y=-x,-y
            row.append([x,y if region>0 else -y])
        full.append(row)
    D=[r[b][0]for r in full];assert all(r[b][1]==0 for r in full) and min(D)>0
    peak=[sum(abs(x)+abs(y)for x,y in r)for r in full]
    assert max(peak)<1<<64
    rho=max((x+d-1)//d for x,d in zip(peak,D))
    return np.array(full,np.int64),np.array(D,np.int64),rho
def apply(lib,a,ax,region):
    x=np.ascontiguousarray(np.moveaxis(a,ax,-2))
    n=x.shape[-2]
    w,d,r=matrix(n,region)
    y=np.empty_like(x)
    lib.fourier(x.size//(2*n),n,ptr(w),ptr(d),ptr(x),ptr(y))
    return np.moveaxis(y,-2,ax),r
@lru_cache(None)
def half(n,history):
    if not history:return None,tuple(int(v)for v in matrix(n,1)[1])
    _,d=half(n,history[:-1]);s=n-1
    w=[];new=[]
    for i in range(n):
        if history[-1]=='0':
            row=[(x*comb(s-j,i-j))<<(s-i)if j<=i else 0 for j,x in enumerate(d)]
        else:
            row=[(x*comb(j,i))<<i if i<=j else 0 for j,x in enumerate(d)]
        den=sum(row);assert den>0
        w.append([int(x*Q//den)for x in row]);new.append(den)
    return np.array(w,np.int64),tuple(new)
def split(lib,a,path):
    l=len(path)-1;k=seq[l%5]
    axis=path[l%5::5];n=dims[k]
    w,_=half(n,axis)
    z=np.ascontiguousarray(np.moveaxis(a,k,-1))
    y=np.empty_like(z)
    lib.halfcube(z.size//n,n,ptr(w),ptr(z),ptr(y))
    return np.moveaxis(y,-1,k)
def dev(theta,m,path,e):
    w,(c,s)=coords(theta)
    dx=[]
    for i,z in enumerate(w):
        b=path[seq.index(i)::5]
        l=R(int(b or '0',2),1<<len(b));h=l+R(1,1<<len(b))
        dx.append(2*max(abs(z-l),abs(z-h))/(1+l*z))
    lower=[int(v)-e for v in m.min(axis=0)]
    upper=[int(v)+e for v in m.max(axis=0)]
    x=lower[2]-upper[0],upper[2]-lower[0]
    y=-2*upper[1],-2*lower[1]
    assert all(c*u+s*v>0 for u,v in itertools.product(x,y))
    dx.append(max(abs(c*v-s*u)/(c*u+s*v)for u,v in itertools.product(x,y)))
    err=sum(t*a/10 for t,a in zip(dx,[27,35,65,15,25,5]))
    assert err<=maxdev and len(dx)==6 and max(dx)<=R(1,8000)
    return dict(dev_femtounits=math.ceil(err*10**15),
                coordinate_femtounits=[math.ceil(b*10**15) for b in dx])
def check(lib,theta,region,owner,paths,prefix,e,candidates):
    # Transfer ownership on the heavy branch. Depth does not control storage.
    if len(paths)==1:
        assert paths[0]==prefix
        y=np.ascontiguousarray(owner.pop()).reshape(-1,3)
        assert e<600000
        def le(t):return lib.covers(len(y),ptr(y),int((2*t-1)*Q)-2*e)==1
        if not le(t0):
            assert le(t1)and region==(1,-2,1,-2,1)
            candidates.append(dict(path=prefix,**dev(theta,y,prefix,e)))
        return
    groups=[([p for p in paths if p.startswith(prefix+t)],prefix+t)for t in '01']
    assert min(len(a)for a,h in groups)>0 and sum(len(a)for a,h in groups)==len(paths)
    for j,(a,h) in enumerate(sorted(groups,key=lambda g:len(g[0]))):
        child=[split(lib,owner[0] if not j else owner.pop(),h)]
        check(lib,theta,region,child,a,h,e+511,candidates)
def verify(directory,compiler_path):
    tic=time.perf_counter()
    assert __debug__
    lib=compiler(compiler_path)
    data=directory/'treedata'
    source=(data/'fourier_d3p3.json').read_bytes()
    f=json.loads(source)
    w=json.loads((directory/'score3'/'fixedp3.json').read_bytes())['angle']
    theta=[[R(s)for s in t]for t in w]
    tab,lo=prepare(f,theta);del f
    raw=(data/'treepin_regions.json').read_bytes()
    leaves=json.loads(raw)['regions']
    cells={tuple(r['region']):r['paths']for r in leaves}
    assert len(leaves)==len(cells)==64 and set(cells)==set(itertools.product(*options))
    for p in cells.values():
        assert p and all(set(t)<=set('01')for t in p) and max(map(len,p))<=73
    hit=[];nleaf=0;maxerror=0;nc=0
    order=(0,2,1,4,3)
    def visit(a,b,e):
        nonlocal nc,nleaf,maxerror
        if len(b)==5:
            assert abs(a[...,1]).max()<=e
            r=tuple(b[order.index(i)]for i in range(5));paths=cells[r]
            nleaf+=len(paths);nc+=1
            maxerror=max(maxerror,e+511*max(map(len,paths)))
            h=[np.ascontiguousarray(a[...,0])]
            check(lib,theta,r,h,paths,'',e,hit)
            assert not h
            if nc==1 or nc%8==0:
                print('charts',nc,'leaves',nleaf,'cells remaining',len(hit),'s',round(time.perf_counter()-tic,1),flush=True)
            return
        k=order[len(b)]
        for g in options[k]:
            z,rho=apply(lib,a,k,g);visit(z,b+(g,),1+rho*e);del z
    visit(tab,(),0)
    assert nc==64 and len(hit)==6 and nleaf==1118
    print('Second cover, coordinate maxima (10^-15):',*[max(x['coordinate_femtounits'][j] for x in hit) for j in range(6)])
    summary=dict(charts=nc,leaves=nleaf,residual=len(hit),candidates=hit,max_error_units=maxerror,scale=Q,
                 source=hashlib.sha256(source).hexdigest(),cover=hashlib.sha256(raw).hexdigest(),
                 maxdev_femtounits=max(r['dev_femtounits']for r in hit),reference_floor_1e20=lo,upper=str(t1))
    (here/'angle.json').write_text(json.dumps(summary,indent=1))
    print('max per-entry error',maxerror,'/',Q,'maximum deviation (1e-15)',summary['maxdev_femtounits'])
    print('PASS second tree check, seconds',round(time.perf_counter()-tic,2))
if __name__=='__main__':verify(Path(sys.argv[1]).resolve(),sys.argv[2]if len(sys.argv)>2 else None)
