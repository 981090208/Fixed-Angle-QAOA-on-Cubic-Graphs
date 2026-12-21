"""Exact six-variable derivatives and matrix bounds for the tree score."""
from fractions import Fraction as F
from math import prod
from decimal import Decimal
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

def fmt(q):
    return str(Decimal(q.numerator)/Decimal(q.denominator))

def times(x,y):
    p,q=x;u,v=y
    return (p*u-q*v,p*v+q*u)
def phase(t):
    a,b=t.numerator,t.denominator
    return b*b-a*a,2*a*b,b*b+a*a
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def scale(a,x):
    return x*a[0],x*a[1]
def ipow(z,k):
    return times(z,[(1,0),(0,1),(-1,0),(0,-1)][k%4])
def inverse(H,checkneg=False):
    m=len(H);T=[[F(i==j) for j in range(m)]for i in range(m)]
    Z=[list(map(F,a))+b for a,b in zip(H,T)]
    for i in range(m):
        if checkneg:
            # Pivot equals the next ratio of consecutive leading minors.
            assert Z[i][i]<0
        else:
            j=next(k for k in range(i,m)if Z[k][i])
            Z[i],Z[j]=Z[j],Z[i]
        Z[i]=[x/Z[i][i]for x in Z[i]]
        for k in range(m):
            if k!=i:Z[k]=[a-Z[k][i]*b for a,b in zip(Z[k],Z[i])]
    assert [a[:m]for a in Z]==T
    return [a[m:]for a in Z]
def norm(H):return max(sum(abs(x)for x in row) for row in H)
def roots(t,mix):
    a,b,h=phase(t)
    if mix:
        (a,b),h=times((a,b),(a,b)),h*h
    assert a*a+b*b==h*h
    return (a,b),h
def terms(w,k):
    z,h=w
    a=[(1,0)]
    for t in range(k):a.append(times(a[-1],z))
    D=h**k;a=[scale(u,h**(k-i))for i,u in enumerate(a)]
    v=[(x,-y)for x,y in a[:0:-1]]+a
    assert all(x*x+y*y==D*D for x,y in v)
    return D,[np.array([scale(ipow(u,r),j**r)for j,u in zip(range(-k,k+1),v)],object).T for r in range(4)]
def derivatives(V,d,angles):
    order=(0,2,1,4,3)
    grids=[terms(angles[j],V.shape[j]//2)for j in order]
    div=d*prod(t[0] for t in grids)
    W=V.transpose(order+(5,)).astype(object)
    corr={}
    # Numerators of the input K_ZY are the imaginary Fourier parts.
    def go(R,I,slots):
        a=len(slots)
        if a==5:
            assert I[0]==R[1]==I[2]==0
            assert all(type(x)is int for x in [R[0],I[1],R[2]])
            corr[tuple(slots[order.index(i)] for i in range(5))]=[F(x,div)for x in (R[0],-I[1],R[2])]
            return
        for n,(X,Y)in enumerate(grids[a][1][:4-sum(slots)]):
            A=np.tensordot(X,R,axes=1)
            B=np.tensordot(Y,R,axes=1)
            if I is not None:
                A-=np.tensordot(Y,I,axes=1)
                B+=np.tensordot(X,I,axes=1)
            go(A,B,slots+(n,))
    go(W,None,())
    assert len(corr)==56
    out={}
    w,h=angles[-1]
    for q,(a,b,c)in corr.items():
        for n in range(4-sum(q)):
            C,S=ipow(w,n)
            z=(((0 if any(q) else 2)-a-c) if not n else 0)-((a-c)*C+2*b*S)/h
            out[q+(n,)]=z/4
    assert len(out)==84
    def value(*ids):return out[tuple(ids.count(i)for i in range(6))]
    return value
def absbound(V,d):
    # The two outer mixer frequencies together give
    # |a-c+2b|+|a-c-2b| = 2 max(|a-c|,2|b|).
    s=[0]*6;bw=[x//2 for x in V.shape[:5]]
    for k in zip(*np.nonzero(np.any(V!=0,axis=5))):
        a,b,c=map(int,V[k])
        z=[abs(int(x)-h)for x,h in zip(k,bw)]
        h=sum(z);common=2*max(abs(a-c),2*abs(b))*(h+1)**3
        other=common+2*abs(a+c)*h**3
        for i in range(5):s[i]+=z[i]*other
        s[5]+=common
    return max(s),8*d
