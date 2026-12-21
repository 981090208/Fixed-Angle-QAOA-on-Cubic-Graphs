"""Second evaluation of the fixed-angle local expectations.
Run after export_d.py. See NOTES.md for the rounding argument."""
from second_d import *
from math import isqrt
S=1<<54
# absolute error strictly less than LIMIT / S for every correlator
LIMIT=4300000
def ratio_sqrt(q):
    assert q>=0
    return isqrt((q.numerator*S*S)//q.denominator)
def mix(t):
    assert t>=0
    return [ratio_sqrt(1/(1+t*t)),ratio_sqrt(t*t/(1+t*t))]
def ph(t):
    # integer unit-circle numerator of exp(-i gamma), gamma=2atan(t)
    n,d=t.numerator,t.denominator
    a,b,c=d*d-n*n,-2*n*d,d*d+n*n
    assert a*a+b*b==c*c
    x,y,z=1,0,1
    tab={}
    for j in range(33):
        tab[j]=[x*S//z,y*S//z]
        tab[-j]=[x*S//z,-y*S//z]
        x,y,z=a*x-b*y,b*x+a*y,z*c
    return np.array([tab[k]for k in range(-32,33)],np.int64)
def build_int(cc):
    dll=home/('qint.dll' if os.name=='nt'else'qint.so')
    if cc:
        command=[cc]+(['cc']if Path(cc).stem.lower()=='zig'else[])
        command+=['-std=c11','-O3','-fPIC','-ftrapv','-fno-strict-aliasing','-shared','qint.c','-o',dll.name]
        subprocess.run(command,cwd=home,check=True)
    lib=ct.CDLL(str(dll))
    I,V=ct.c_int,ct.c_void_p
    lib.evolve.argtypes=[I,I,ct.c_int64]+[V]*5;lib.evolve.restype=None
    lib.finish.argtypes=[I,I,I]+[V]*6;lib.finish.restype=None
    return lib
def forward_int(a,b,e,tab,M,lib):
    t=cut(a+b,e)
    s=cut(a,[(i,j)for i,j in e if min(i,j)<2])
    assert t.max()<=32 and s.max()<=32
    p,q,r=tab[0][32+t],tab[1][32+t],tab[2][32+s]
    z=np.empty((1<<b,1<<b,2),np.int64)
    lib.evolve(a,b,ratio_sqrt(Fraction(1,1<<a)),ptr(p),ptr(q),ptr(r),ptr(M),ptr(z))
    return z
def solve(cc):
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    start=time.monotonic();lib=build_int(cc)
    cfg=json.loads((folder/'parameters.json').read_text())
    gs,bs=[[Fraction(w)for w in row]for row in cfg['angle']]
    assert gs==[Fraction(n,10**9)for n in [214115475,421851979,506068104]]
    assert bs==[Fraction(n,10**9)for n in [697357376,494910459,240132393]]
    assert (cfg['six'],cfg['scale'])==(165,100000)
    tab=list(map(ph,gs));M=np.array(list(map(mix,bs)),np.int64)
    @lru_cache(None)
    def outer(b):
        B=1<<b;T=3**b
        bits=(np.arange(B)[:,None]>>np.arange(b))&1
        trits=(np.arange(T)[:,None]//(3**np.arange(b)))%3-1
        key=(bits[:,None,:]-bits[None,:,:])@(3**np.arange(b))
        key+=(T-1)//2
        C=tab[0][32+bits@trits.T,0]
        return np.ascontiguousarray(key,np.int32),np.ascontiguousarray(C,np.int64)
    classes,keys,vals=parents(cfg['rows'])
    worst=(10**30,-1);total=0;err=0;raw=0;nbi=0
    # Optional use of separate classification/cut checker in same pass.
    glib=build(cc)
    for j,cl in enumerate(classes):
        a,b,e=basegraph(*cl)
        assert a<=6 and b<=8
        grp=induced(*cl);seen=set();size=0
        Q=forward_int(a,b,e,tab,M,lib)
        key,C=outer(b)
        with np.load(folder/('%03d.npz'%j),allow_pickle=False)as z:
            H,E,P,cost,pot,c,rad=[z[k]for k in ['H','E','ptr','d','potential','c','rad']]
        N=len(E)
        assert len(P)==len(H)+1 and P[0]==0 and P[-1]==N and E.dtype==np.uint8 and E.shape==(N,16)
        D=np.empty(N,np.int32);V=np.empty_like(D);R=np.empty(N,np.int64)
        for h,p,q in zip(H,P[:-1],P[1:]):
            assert 0<=p<q<=N
            pairs=edges(b,int(h));star=E[p:q]
            size+=coverage(pairs,star,grp,seen)
            es=np.array(e+[(x+a,y+a)for x,y in pairs],np.int32)
            code=glib.scan(a,b,ptr(es),len(es),ptr(star),q-p,ptr(keys),ptr(vals),len(keys),ptr(D[p:q]),ptr(V[p:q]))
            assert code==0,(j,p,code)
            u=cut(b,pairs)
            assert u.max()<=32
            hh=np.ascontiguousarray(tab[0][32+u[None,:]-u[:,None]])
            lib.finish(b,3**b,q-p,ptr(Q),ptr(hh),ptr(key),ptr(C),ptr(star),ptr(R[p:q]))
        assert count(tuple(3-s.bit_count()for s in cl[2]))==size
        assert np.array_equal(D,cost)and np.array_equal(V,pot)
        assert int(rad)==60*4**a*2**b+4 and np.max(np.abs(c))<=1<<51
        dev=int(np.abs(R-c.astype(np.int64)*16).max())
        assert dev<=LIMIT+16*int(rad)
        err=max(dev,err);raw+=size;nbi+=int((D==0).sum())
        for i,(r,d,v) in enumerate(zip(R,D,V)):
            k=total+i
            low=(S-int(r)-LIMIT)*50000+S*(500*int(d)-int(v))
            if k==0:
                assert cl==(0,(),(1,1,2,2,4,4,8,8)) and H[0]==0 and (D[i],V[i])==(0,0)
                assert sorted(E[0])==sorted([1<<x for x in range(8)]*2)
                tree=int(r)
            elif k==930448:
                assert cl==(2,(3,),()) and (D[i],V[i])==(30,0)
                k4=int(r)
            else:
                assert low>=79377*S,(k,low/(100000*S))
                worst=min(worst,(low,k))
        total+=N
        if j%10==0:print(j,total,'elapsed',round(time.monotonic()-start,2),flush=True)
    assert (total,raw,nbi)==(930449,76999584,7307) and worst[1]==929606
    result={'total':total,'raw':raw,'bipartite':nbi,'scale':S,'error_units':LIMIT,'minimum_lower_numerator':worst[0],
            'denominator':100000*S,'argmin':worst[1],'lower_bound_decimal':worst[0]/(100000*S),
            'max_mismatch_units':err,'tree_correlator':tree,'K4_correlator':k4}
    print(result,flush=True)
    (home/'strict.json').write_text(json.dumps(result,indent=1))
    print('PASS integer cross-check, seconds',round(time.monotonic()-start,2))
if __name__=='__main__':solve(sys.argv[1]if len(sys.argv)>1 else None)
