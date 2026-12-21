"""Integer contraction of any fixed cubic p=3 schedule.
Coordinates (tan(gamma_j/2),tan(beta_j)). Last mixer applied to the observable.
The C part sees only scaled dyadics with a rigorous error allowance.
"""
from cones import *
from fractions import Fraction as R
from math import isqrt
import sys
lib2=ct.CDLL(str(BASE/('kernel3.dll' if os.name=='nt' else 'kernel3.so')))
lib2.contract.argtypes=[I,I,P,P,P,P,P];lib2.contract.restype=I
lib2.aggregate.argtypes=[I,I,P,P,P,P,P,P,P];lib2.aggregate.restype=I
S=1<<50
FOLDER=BASE/'score3'
def fixed(w):return tuple(tuple(R(x) for x in row) for row in w)
def treeparam():
    return fixed(jread(FOLDER/'fixedp3.json')['angle'])
def rot(t):
    a,b=t.numerator,t.denominator
    return b*b-a*a,2*a*b,b*b+a*a
def phase(t,m):
    a,b,d=rot(t)
    c=[0]*(2*m+1);s=c[:]
    c[m]=d**m
    for j in range(1,m+1):
        x,y=c[m+j-1],s[m+j-1]
        c[m+j]=c[m-j]=(a*x-b*y)//d
        s[m+j]=(b*x+a*y)//d;s[m-j]=-s[m+j]
    return np.array(c,dtype=object),np.array(s,dtype=object),d**m
def counts(a,E):
    x=np.arange(1<<a)
    return sum((((x>>i)^(x>>j))&1) for i,j in E)
def parts(i):
    t=catalogue()[i];a=6-t[0];k=len(t[-1])
    e=list(ends(t[0]));h=e+[members(z) for z in t[1]]
    return a,k,e,h,unpack(t)[1]
def signedroot(x,d2):
    a=int(x)*S;v=isqrt(a*a//d2)
    return v if a>=0 else -v
def pair(p,q):return np.ascontiguousarray(np.stack([p,q],axis=-1),dtype=np.int64)
@lru_cache(None)
def conditional(i,g,b):
    a,k,_,_,E=parts(i);m=len(E)
    # x is the peripheral input, y is the inner output of mixer 1.
    h=counts(a+k,E).reshape((1<<k,1<<a)).T
    x=np.arange(1<<a);c,s,d=phase(g,m)
    r,u=c[m-h],s[m-h]
    v,w=b.numerator,b.denominator
    for j in range(a):
        at=x^(1<<j)
        r,u=w*r+v*u[at],w*u-v*r[at]
    d2=(1<<a)*d*d*(v*v+w*w)**a
    f=np.frompyfunc(lambda z:signedroot(z,d2),1,1)
    y=pair(f(r),f(u))
    assert np.max(np.abs(y))<=S
    return y
def phaseop(r,u,d,z,t,m):
    x,y,v=phase(t,m)
    c,s=x[z+m],y[z+m]
    return c*r-s*u,s*r+c*u,d*v
def insideobs(i,th):
    ga,b=th;a,k,e,h,_=parts(i)
    M=1<<a;x=np.arange(M)
    c,s,d=rot(b[2]);q=1-2*((x^(x>>1))&1)
    r=np.zeros((M,M),object);u=r.copy()
    for flip in range(4):
        v=c*c if not flip else -s*s if flip==3 else c*s
        (r if flip in (0,3) else u)[x^flip,x]=q.astype(object)*v
    z=counts(a,e);r,u,d=phaseop(r,u,d*d,z[:,None]-z[None,:],ga[2],len(e))
    p,t=b[1].numerator,b[1].denominator
    for j in range(a):
        w=x^(1<<j)
        # left multiplication by M^dagger, right by M
        r,u=t*r-p*u[w,:],t*u+p*r[w,:]
        r,u=t*r+p*u[:,w],t*u-p*r[:,w];d*=t*t+p*p
    z=counts(a,h)
    r,u,d=phaseop(r,u,d,z[:,None]-z[None,:],ga[1],len(h))
    V=pair(r*S//d,u*S//d)
    assert np.max(abs(V))<=S
    return V
def periph(i,th):
    ga,b=th;a,k,e,h,_=parts(i);s=catalogue()[i][-1]
    c,u,d=rot(b[0]);x,y,f=phase(ga[1],3)
    T=np.zeros((7,2,2,2),np.int64)
    for j in range(7):
        r,p=x[j],y[j]
        T[j,:,:,0]=np.array([[r*d,p*u],[-p*u,r*d]],object)*S//(f*d)
        T[j,0,0,1]=p*c*S//(f*d);T[j,1,1,1]=-p*c*S//(f*d)
    Y=np.arange(1<<a)
    ids=np.empty((len(Y),len(Y),k),np.uint8)
    for j,z in enumerate(s):
        t=sum((Y>>l)&1 for l in members(z))
        ids[:,:,j]=3+t[:,None]-t[None,:]
    assert np.max(abs(T))<=S and np.all(ids<=6)
    return T,ids
def kernel(i,th):
    a,k,_,_,_=parts(i)
    X=conditional(i,th[0][0],th[1][0]);K=insideobs(i,th)
    T,idx=periph(i,th)
    Q=np.zeros((1<<k,1<<k,2),np.int64)
    err=lib2.contract(a,k,ptr(X),ptr(K),ptr(T),ptr(idx),ptr(Q))
    assert err==0,(i,err)
    return Q
@lru_cache(None)
def weights(g):
    c,u,d=phase(g,8)
    p=pair(c*S//d,u*S//d)
    W=np.zeros(17*9*6,dtype=np.int64)
    for a in range(17):
        for b in range(9):
            for t in range(6):
                if a+2*b+3*t<=16:W[a+17*b+153*t]=S*(c[9]**a*c[10]**b*c[11]**t)//(d**(a+b+t))
    assert max(abs(W))<=S
    return p,W
def compute(i,th,arr,Q=None):
    a,k,e,_,_=parts(i)
    y=arr
    if Q is None:Q=kernel(i,th)
    g=th[0][0]
    p,W=weights(g)
    out=np.empty(len(y['ext']),np.int64)
    rc=lib2.aggregate(k,len(y['core']),ptr(Q),ptr(y['core']),ptr(y['index']),ptr(y['ext']),ptr(p),ptr(W),ptr(out))
    assert rc==0,(i,rc)
    # returned score = (1 - correlation)/2. Coordinate radius below is for correlation.
    return out,60*(4**a)*(2**k)+4
