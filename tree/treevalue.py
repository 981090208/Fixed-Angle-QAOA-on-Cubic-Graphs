"""Lower bound from a separate sum over pairs of computational-basis histories.
For rational tangents, integer arithmetic throughout. Use a central tree edge with
p layers of branches. The formula represents d-regular unweighted MaxCut for
girth at least 2p+2.
"""
from common import *
from fractions import Fraction as R
from itertools import product

spins=np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
phase=(spins@np.diag([1,-1])@spins.T)//2
@lru_cache(None)
def digits(p):
    return np.array(list(product(range(4),repeat=p))).T
def phase_op(v,k,M):
    # First digit = first round. Apply a four-by-four matrix to digit k.
    return (M@v.reshape(-1,4,4**k)).ravel()
def score(d,t):
    g,b=np.split(t,2);p=len(g)
    N=4**p
    prod0=np.full(N,.5+0j)
    msg=np.ones(1)
    for r in range(1,p+1):
        n=4**r
        x=digits(r);z=prod0[::N//n]*np.repeat(msg**(d-1),4)
        z*=np.array([1,0,0,1])[x[-1]]
        msg=z
        for j in range(r):
            msg=phase_op(msg,r-1-j,np.exp(1j*g[j]*phase))
        if r==p:
            c=np.cos(2*b[-1]);s=1j*np.sin(2*b[-1])
            z=prod0*msg**(d-1)*np.array([c,s,-s,-c])[x[-1]]
            msg=z
            for j in range(p):msg=phase_op(msg,p-1-j,np.exp(1j*g[j]*phase))
            return .5*(1.-float((z@msg).real))
        c=np.cos(b[r-1]);s=np.sin(b[r-1]);u=1j*c*s
        prod0*=np.array([c*c,u,-u,s*s])[digits(p)[r-1]^digits(p)[r]]
def biside(a,b):
    r,s=a;x,y=b
    return r*x-s*y,r*y+s*x
def bipow(v,n):
    w=v
    for j in range(n-1):w=biside(w,v)
    return w
def phase_pair(z,k,A,B):
    x,y=z
    return phase_op(x,k,A)-phase_op(y,k,B),phase_op(y,k,A)+phase_op(x,k,B)
def ratpair(a):
    t=R(a);p,q=t.numerator,t.denominator
    return q*q-p*p,2*p*q,q*q+p*p
def weight(m):
    u,v=R(m).numerator,R(m).denominator
    return (np.array([v*v,0,0,u*u],object),np.array([0,u*v,-u*v,0],object)),u*u+v*v
def exactscore(d,ga,bt):
    p=len(ga);assert p==len(bt) and p>=1 and d>=2
    N=4**p
    pr=(np.ones(N,object),np.zeros(N,object));pd=2
    msg=(np.ones(1,object),np.zeros(1,object));md=1
    mat=[]
    for g in ga:
        c,s,k=ratpair(g)
        M=np.where(phase==0,k,c).astype(object)
        h=np.array(phase,object)*s
        mat.append((M,h,k))
    for r in range(1,p+1):
        n=4**r
        x=digits(r)
        z=biside(tuple(a[::N//n] for a in pr),bipow(tuple(np.repeat(a,4) for a in msg),d-1))
        den=pd*md**(d-1)
        z=tuple(a*np.array([1,0,0,1],object)[x[-1]] for a in z)
        msg=z;md=den
        for j in range(r):
            A,B,C=mat[j]
            msg=phase_pair(msg,r-1-j,A,B);md*=C
        if r==p:
            c,s,k=ratpair(bt[-1]);den=pd*md**(d-1)*k
            z=biside(pr,bipow(msg,d-1))
            z=biside(z,(np.array([c,0,0,-c],object)[x[-1]],np.array([0,s,-s,0],object)[x[-1]]))
            msg=z;md=den
            for j in range(p):
                A,B,C=mat[j]
                msg=phase_pair(msg,p-1-j,A,B);md*=C
            val,im=biside(z,msg);real=sum(val)
            assert sum(im)==0 and abs(real)<=den*md and type(real)==int
            return (1-R(real,den*md))/2
        w,k=weight(bt[r-1])
        pr=biside(pr,tuple(a[digits(p)[r-1]^digits(p)[r]] for a in w));pd*=k
