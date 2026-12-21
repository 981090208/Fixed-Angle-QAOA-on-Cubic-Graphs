"""Rigorous upper bound for the 3-regular tree edge at depth 3.

Coherent parameters (gamma_1,4 beta_1,gamma_2,4 beta_2,gamma_3).
The last beta has been eliminated analytically. First check the exact integer
Fourier series via fastfourier.py. Use the C kernel compiled from cubectl.c
(with signed 128-bit integer support, e.g. clang or GCC).
"""
from common import *
from collections import Counter
from hashlib import sha256
from time import perf_counter
S=1<<56
dims=(51,15,25,7,9)
order=(0,2,1,4,3)
lib0=ct.CDLL(str(root/('cubectl.dll' if os.name=='nt' else 'cubectl.so')))
I=ct.c_int;L=ct.c_int64;P=ct.c_void_p
lib0.complexop.argtypes=[I,I,P,P,P];lib0.complexop.restype=L
lib0.splitop.argtypes=[I,I,P,P,P,L];lib0.splitop.restype=I
lib0.testpsd.argtypes=[I,P,L];lib0.testpsd.restype=I
assert lib0.initcheck()==1 and np.dtype(np.int64).itemsize==8
def roundrat(x,y):
    assert y>0
    return (2*x+int(y))//(2*int(y))
@lru_cache(None)
def control(m,reg):
    raw=[]
    for k in range(-m,m+1):
        a=[(1,0)]
        for sign in [1]*(m+k)+[-1]*(m-k):
            b=[(0,0)]*(len(a)+1)
            for j,(x,y) in enumerate(a):
                b[j]=(b[j][0]+x,b[j][1]+y)
                b[j+1]=(b[j+1][0]+x-sign*y,b[j+1][1]+y+sign*x)
            a=b
        t=(-1 if abs(reg)==2 and k%2 else 1)
        s=1 if reg>0 else -1
        raw.append([(t*x,t*y*s) for x,y in a])
    den=tuple(x for x,y in raw[m])
    assert min(den)>0 and all(y==0 for x,y in raw[m])
    A=np.array([[[roundrat(S*x,z),roundrat(S*y,z)] for (x,y),z in zip(a,den)] for a in raw],np.int64)
    a=np.ascontiguousarray(A.transpose(1,0,2))
    # Safe integer row bound for the exact complex transformation in max norm.
    high=max(sum(abs(int(v)) for v in row.flat)+2*m+1 for row in a)
    return a,den,(high+S-1)//S
def base_tensor():
    z=jread(FOLDER/'fourier_d3p3.json')
    assert z['denpow']<=56
    scale=S//2**z['denpow']
    x=np.zeros(dims+(3,2),np.int64)
    for j,terms in enumerate(z['F']):
        k=np.array([t[0] for t in terms])
        assert np.all(k[:,1::2]%2==0)
        k[:,1::2]//=2
        h=np.array(dims)//2
        assert np.all(abs(k)<=h)
        assert len(terms)==len(set(tuple(q[0]) for q in terms))
        x[tuple((k+h).T)+(j,int(j==1))]=np.array([int(t[1])*scale for t in terms],dtype=np.int64)
    return x
def transform(x,k,reg,eps):
    a=np.ascontiguousarray(np.moveaxis(x,k,-2))
    b=np.empty_like(a)
    n=a.shape[-2];M,den,rho=control(n//2,reg)
    m=a.size//(2*n)
    val=lib0.complexop(n,m,pointer(a),pointer(M),pointer(b))
    if val<0:raise ArithmeticError((k,reg,val))
    # An exact matrix entry differs from its approximation by <=1/(2S)
    # in either component. The rounded dot product errs by <=1/(2S).
    err=rho*eps+(val+S+2*S-1)//(2*S)
    return np.moveaxis(b,-2,k),err
@lru_cache(None)
def splitmat(den,side):
    n=len(den)-1
    A=[];D=[]
    dd=den if side==0 else den[::-1]
    for i in range(n+1):
        w=[int(t)*comb(n-j,n-i)*2**(n-i) if j<=i else 0 for j,t in enumerate(dd)]
        s=sum(w);D.append(s)
        A.append([roundrat(S*v,s) for v in w])
    g=math.gcd(*D)
    if side:A=[line[::-1] for line in A[::-1]];D=D[::-1]
    return np.array(A,np.int64),tuple(x//g for x in D)
def brute_control(q,t):
    nbad=lib0.testpsd(int(q.size//3),pointer(q),t)
    assert nbad>=0
    return nbad
def cut(q,k,den,t):
    a=np.ascontiguousarray(np.moveaxis(q,k,-2))
    n=a.shape[-2];m=a.size//(3*n)
    r=[]
    for side in (0,1):
        M,dd=splitmat(den[k],side)
        w=np.empty_like(a)
        nb=lib0.splitop(n,m,pointer(a),pointer(M),pointer(w),t)
        if nb<0:raise ArithmeticError(('split',nb))
        z=list(den);z[k]=dd
        r.append((nb,np.moveaxis(w,-2,k) if nb else None,z))
    return r
def check(proof,save,target='0.79239843',allreg=True,limit=64):
    upper=R(target)
    den0=[control(n//2,1)[1] for n in dims]
    opts=[(1,),(1,-1,2,-2),(1,-1),(1,-1,2,-2),(1,-1)]
    data={'upper':target,'N':S,'source':sha256((FOLDER/'fourier_d3p3.json').read_bytes()).hexdigest(),'regions':[]}
    t0=perf_counter()
    def go(x,reg,eps,j):
        if j==5:
            assert np.max(np.abs(x[...,1]))<=eps
            a=np.ascontiguousarray(x[...,0])
            paths,initial,peak=proof(a,reg,eps,upper,den0)
            e=dict(region=reg,eps=eps,initial=initial,paths=paths,peak=peak)
            data['regions'].append(e)
            print('region',len(data['regions']),reg,'eps',eps,'nbad',initial,'leaves',len(paths),'maxd',max(map(len,paths)),'peak',peak,'wall',round(perf_counter()-t0,2),flush=True)
            return
        k=order[j]
        for sign in opts[k]:
            if len(data['regions'])>=limit:return
            v,h=transform(x,k,sign,eps)
            u=list(reg);u[k]=sign
            go(v,u,h,j+1)
            if not allreg:break
    print('start',target,flush=True)
    go(base_tensor(),[1]*5,0,0)
    if len(data['regions'])==64:
        assert set(tuple(e['region']) for e in data['regions'])==set(product(*opts))
        name='upper_p3_'+target.replace('.','_')+'.json'
        save(FOLDER/name,data)
        print('checked threshold',target,len(data['regions']),sum(len(e['paths']) for e in data['regions']),max(e['eps'] for e in data['regions']),flush=True)
