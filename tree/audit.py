"""Additional exact and combinatorial checks of the tree certificates.
These tests are separate from the scripts which actually prove positivity.
"""

from treevalue import *
from cubecert import control,splitmat,S
from fractions import Fraction as R
from itertools import product
from collections import Counter
from math import comb
from hashlib import sha256
folder=root/'treedata'
def prefix(L):
    s=sorted(L)
    assert all(set(y)<=set('01') for y in s)
    assert all(not v.startswith(t) for t,v in zip(s,s[1:]))
    assert sum(R(1,1<<len(t)) for t in s)==1
def mult(a,b):
    x,y=a;v,w=b
    return x*v-y*w,x*w+y*v
def power(a,n):
    x=(1,0)
    for _ in range(n):x=mult(x,a)
    return x
def check_control():
    rows=0
    for m in [1,3,4,7,12,13,25]:
        for reg in [1,-1,2,-2]:
            q,d,rho=control(m,reg)
            for j in range(2*m+1):
                assert d[j]==sum(comb(m,k)*comb(k,j-k) * 2**j//(2**(j-k)) for k in range((j+1)//2,min(m,j)+1))
                for k in range(-m,m+1):
                    a,b=0,0
                    sign=1 if reg>0 else -1
                    for i in range(max(0,j-(m-k)),min(j,m+k)+1):
                        s=comb(m+k,i)*comb(m-k,j-i)*(-1 if abs(reg)==2 and k%2 else 1)
                        x,y=mult(power((1,sign),i),power((1,-sign),j-i))
                        a+=s*x;b+=s*y
                    assert 2*abs(int(q[j,m+k,0])*d[j]-a*S)<=d[j]
                    assert 2*abs(int(q[j,m+k,1])*d[j]-b*S)<=d[j]
                    rows+=1
        # Check midpoint split weights from the de Casteljau algorithm in
        # normalized, rather than unnormalized, Bernstein coordinates.
        n=2*m
        for side in [0,1]:
            mat,dd=splitmat(d,side)
            for j in range(n+1):
                top=j if side==0 else n-j
                v=[]
                for r in range(n+1):
                    k=r if side==0 else n-r
                    v.append(R(comb(top,k)*d[r],comb(n,r)))
                den=sum(v)
                assert all(2*abs(R(int(h))-S*value/den)<=1 for h,value in zip(mat[j],v))
    print('independent control entries',rows,flush=True)
def testpoint(data,w):
    # Evaluate exact stored coefficients using a common denominator, powers
    # of rational points on the unit circle, and no trigonometric calls.
    g,b=w; hs=[harmonic_axis(t,m,j) for t,m,j in zip([g[0],b[0],g[1],b[1],g[2]],[25,7,12,3,4],[1,2,1,2,1])]
    d=(1<<data['denpow'])*math.prod(h[1] for h in hs)
    vals=[]
    for tag,poly in enumerate(data['F']):
        a=0;c=0
        for (i,j,k,l,t),u in poly:
            assert j%2==0 and l%2==0
            x,y=1,0
            for h,z in zip(hs,[i+25,j//2+7,k+12,l//2+3,t+4]):
                v,w0=h[0][0,z],h[0][1,z]
                x,y=x*v-y*w0,x*w0+y*v
            a+=x*u;c+=y*u
        if tag==1:a,c=-c,a
        assert c==0
        vals.append(R(a,d))
    x,y,z=vals
    c,s,r=ratpair(b[-1])
    f=(1-(c*c*x+2*c*s*y+s*s*z)/r**2)/2
    exp=exactscore(3,*w)
    assert exp==f
    print('exact direct and Fourier agree at',float(f),'bits',exp.denominator.bit_length(),flush=True)
def harmonic_axis(e,k,mult=1):
    # exp(i a)=(q+ip)^2/(q^2+p^2), with p/q=tan(a/2).
    # mult=2 for a=4 beta, using tan(beta).
    p,q=R(e).numerator,R(e).denominator;D=p*p+q*q
    u,v=q*q-p*p,2*p*q
    if mult==2:u,v,D=u*u-v*v,2*u*v,D*D
    a,b=1,0
    t=[]
    for j in range(k+1):
        t.append((a*D**(k-j),b*D**(k-j)))
        a,b=a*u-b*v,b*u+a*v
    z=[(a,-b) for a,b in t[1:][::-1]]+t
    return np.array(z,object).T,D**k
def audit():
    pins=jread(folder/'treepin.json')
    rows=jread(folder/'treepin_regions.json')
    assert rows['source']==sha256((folder/'fourier_d3p3.json').read_bytes()).hexdigest()
    assert rows['global_upper']=='0.79239843' and rows['test_above']=='0.79239842876351'
    assert len(rows['regions'])==64
    for r in rows['regions']:prefix(r['paths'])
    assert len(pins)>0
    assert all(any(x['region']==p[0] and p[1] in x['paths'] for x in rows['regions']) for p in pins)
    check_control()
    data=jread(folder/'fourier_d3p3.json')
    for w in [([R(2,3),R(-1,7),R(3,8)],[R(4,9),R(1,3),R(-3,5)]),
              ([R(1,5),R(3,7),R(-1,2)],[R(-2,3),R(-1,3),R(2,5)])]:
        testpoint(data,w)
