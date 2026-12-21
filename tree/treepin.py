"""Locate every global three-step maximizer on the cubic tree.
Extends the integer PSD verification of cubecert. A candidate cell is
accepted only if it is inferior to a known point or if we certify that
the final maximizing mixer and all other coordinates differ too little
to affect the fixed-angle comparison. All branch decisions are rational.
"""
import cubecert as cc
from cubecert import *
from treevalue import exactscore
from kernel3 import treeparam
target='0.79239842876351'
MAXDEV=R('.00120')
REG=(1,-2,1,-2,1)
TH=treeparam()
def center(g,b):
    def mix(v):
        assert 0<v<1 and R(2)*v>1-v*v
        return (1-v*v)/(2*v)
    return g[0],mix(b[0]),g[1],mix(b[1]),g[2]
ref=center(*TH)
def final(v):
    t=2*v/(1-v*v)
    return (1-t*t)/(1+t*t),2*t/(1+t*t)
c0,s0=final(TH[1][2])
axis=(4,3,2,0,1)
def distances(path):
    out=[]
    for i,w in enumerate(ref):
        z=path[axis.index(i)::5]
        n=1<<len(z);l=R(int(z or '0',2),n);r=l+R(1,n)
        e=max(abs(l-w),abs(r-w))
        # |alpha-alpha0| <= 2|tan((alpha-alpha0)/2)|.
        out.append(2*e/(1+l*w))
    return out
def direction(A,eps):
    # Four times harmonic coefficients of cos 4beta_3 and sin 4beta_3.
    a=[(int(A[...,j].min())-eps,int(A[...,j].max())+eps) for j in range(3)]
    x=[a[2][0]-a[0][1],a[2][1]-a[0][0]]
    y=[-2*a[1][1],-2*a[1][0]]
    d=R(0)
    for u,v in product(x,y):
        h=c0*u+s0*v
        if h<=0:return None
        d=max(d,abs(c0*v-s0*u)/h)
    return d
# Change of one single-edge expectation per unit angle change.
# First phase on |+>^n: std(C) = sqrt(m)/2 <= 2.7. Subsequently
# use half the generator range. For the mixer variable 4*beta divide by four.
weights=(R('2.7'),R('3.5'),R('6.5'),R('1.5'),R('2.5'),R('.5'))
def qualifies(reg,A,path,eps):
    if tuple(reg)!=REG or len(path)<50:return None
    d=distances(path)
    if sum(u*v for u,v in zip(d,weights))>=MAXDEV:return None
    b=direction(A,eps+len(path)*230)
    if b is None:return None
    d.append(b);v=sum(u*w for u,w in zip(d,weights))
    if v<=MAXDEV:return (v,d)
pins=[]
def pinnedproof(q,level,eps,upper,den0):
    maxd=160
    b=math.floor((2*upper-1)*S)-2*(eps+230*maxd)
    upper_all=R('.79239843')
    b_all=math.floor((2*upper_all-1)*S)-2*(eps+230*maxd)
    assert 0<b<b_all and 0<upper<upper_all<1
    bad=brute_control(q,b)
    if not bad:return [''],0,0
    stack=[(q,den0,'')];paths=[];count=0;peak=0
    while stack:
        A,den,path=stack.pop()
        depth=len(path)
        value=qualifies(level,A,path,eps)
        if value is not None and brute_control(np.ascontiguousarray(A),b_all)==0:
            v,ds=value
            pins.append((tuple(level),path,math.ceil(v*10**12),[math.ceil(d*10**12) for d in ds]))
            paths.append(path)
            if len(pins)<5: print('pin',len(pins),depth,path,float(v),flush=True)
            continue
        if depth>=110 or count>=2700:
            raise ArithmeticError(('unproved',level,depth,count,peak,path,[float(t) for t in distances(path)]))
        k=axis[depth%5]
        children=cut(A,k,den,b);count+=1
        for side,(n,A0,D) in sorted(enumerate(children),key=lambda r:-r[1][0]):
            string=path+str(side)
            if n:stack.append((A0,D,string))
            else:paths.append(string)
        peak=max(peak,len(stack))
        if count%200==0:print('inner',level,count,depth,peak,flush=True)
    assert sum(1<<(maxd-len(t)) for t in paths)==1<<maxd
    return paths,bad,peak
def run():
    assert __debug__ and exactscore(3,*TH)>R(target)
    def store(name,data):
        data['test_above']=data.pop('upper')
        data['global_upper']='0.79239843'
        jwrite(FOLDER/'treepin_regions.json',data)
    pins.clear()
    cc.check(pinnedproof,store,target,True,64)
    assert len(pins)==6 and max(max(t[3]) for t in pins)<=125000000
    jwrite(FOLDER/'treepin.json',pins)
    print('located all maxima',len(pins),'decimals 10^-12',max(t[2] for t in pins),[max(t[3][j] for t in pins) for j in range(6)],flush=True)
if __name__=='__main__':run()
