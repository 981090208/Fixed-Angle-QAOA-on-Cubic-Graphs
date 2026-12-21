"""Contract the depth-three tree at a rational reference by paired histories."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import numpy as np

def mult(a,b):
    x,y=a;u,v=b
    return x*u-y*v,x*v+y*u
def circle(t):
    u,v=t.numerator,t.denominator
    return v*v-u*u,2*u*v,v*v+u*u
def _array(x):
    return np.array(x,dtype=object)
@lru_cache(None)
def paths(p):
    return np.array(list(product(range(4),repeat=p)),int).T
SPINS=list(product((1,-1),repeat=2))
@lru_cache(None)
def transfer(x):
    c,s,z=circle(x)
    k=_array([[(a*b-i*j)//2 for a,i in SPINS]for b,j in SPINS])
    # The tangents may have arbitrarily large numerators near gamma=pi.
    # Avoid NumPy inferring a fixed-width integer for the two scalar inputs.
    return np.where(k==0,_array(z),_array(c)),k*_array(s),z
def apply(P,r):
    a,b=P
    for j,t in enumerate(r):
        x,y,z=transfer(t)
        def mat(B,W):
            U=np.moveaxis(W.reshape((4,)*len(r)),j,0).reshape(4,-1)
            return np.moveaxis((B@U).reshape((4,)*len(r)),0,j).reshape(-1)
        a,b=mat(x,a)-mat(y,b),mat(x,b)+mat(y,a)
    return a,b
def XX(z):
    return mult(z,z)
@lru_cache(None)
def local(p,betas):
    x=paths(p)
    a,b=np.ones(4**p,object),np.zeros(4**p,object)
    den=2
    for j,t in enumerate(betas):
        u,v=t.numerator,t.denominator
        k=x[j]^x[j+1]
        a,b=mult((a,b),(_array([v*v,0,0,u*u])[k],_array([0,u*v,-u*v,0])[k]))
        den*=u*u+v*v
    return (a,b),den
def factor(r):
    z=1
    for t in r:z*=circle(t)[2]
    return z
@lru_cache(None)
def branch(r,b):
    # r holds cost coordinates and b the preceding mixer coordinates.
    assert len(b)+1==len(r)
    if not b:
        MSG=(np.ones(1,object),np.zeros(1,object));D=1
    else:
        MSG,D=branch(r[:-1],b[:-1])
    p=len(r)
    v,d=local(p,b)
    q=mult(v,XX(tuple(np.repeat(w,4)for w in MSG)))
    trace=_array([1,0,0,1])[paths(p)[-1]]
    M=apply((q[0]*trace,q[1]*trace),r)
    den=d*D*D*factor(r)
    for i,w in enumerate(paths(p).T):
        if all(t in (0,3)for t in w):assert (M[0][i],M[1][i])==(den,0)
    return M,den
@lru_cache(None)
def matrix(r,b):
    m,D=branch(r,b);v,d=local(len(r),b)
    w=mult(v,XX(m))
    u=paths(len(r))[-1]
    z=_array([1,0,0,-1])[u]
    y=_array([0,1,-1,0])[u]
    h=((z*w[0],z*w[1]),(-y*w[1],y*w[0]))
    k=[apply(a,r)for a in h]
    den=(d*D*D)**2*factor(r)
    def entry(j,l):
        a,c=mult(h[j],k[l])
        s=sum(a)
        assert type(s)is int and sum(c)==0 and abs(s)<=den
        return Q(s,den)
    assert entry(0,1)==entry(1,0)
    return entry(0,0),entry(0,1),entry(1,1)
def score(t):
    p=len(t)//2
    assert p*2==len(t)
    a,b,c=matrix(t[:p],t[p:-1])
    x,y,h=circle(t[-1])
    return (1-(a*x*x+2*b*x*y+c*y*y)/(h*h))/2
