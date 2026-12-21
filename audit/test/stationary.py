"""Enclose every tree maximizer after both global covers have passed."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import json
import hashlib
import numpy as np

import derivatives as ex
from branches import score

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

root=Path(__file__).resolve().parents[2]
THREE=tuple(map(Q, ".214115475 .421851979 .506068104 .697357376 .494910459 .240132393".split()))
TAU_LO=Q(".7923984287635127")
TAU_HI=Q(".79239843")

def dense(data):
    assert data['denpow']==56 and len(data['F'])==3
    d=1<<56
    dims=(51,15,25,7,9)
    V=np.zeros(dims+(3,),np.int64)
    for j,terms in enumerate(data['F']):
        for k,w in terms:
            assert len(k)==5 and not(k[1]%2 or k[3]%2) and type(w)==int and 0<abs(w)<=d
            pos=tuple((x//2 if i%2 else x)+dims[i]//2 for i,x in enumerate(k))
            assert all(0<=v<s for v,s in zip(pos,dims))
            assert V[pos+(j,)]==0
            V[pos+(j,)]=w
    assert np.array_equal(V[...,0],np.flip(V[...,0])) and np.array_equal(V[...,1],-np.flip(V[...,1]))
    assert np.array_equal(V[...,2],np.flip(V[...,2]))
    return V,d

def check(r):
    data=r/'tree'/'treedata'
    poly=(data/'fourier_d3p3.json').read_bytes()
    regions=(data/'treepin_regions.json').read_bytes()
    info=json.loads(regions)
    assert info['source']==hashlib.sha256(poly).hexdigest()
    assert Q(info['test_above'])==Q('.79239842876351')<TAU_LO and Q(info['global_upper'])==TAU_HI
    assert len(info['regions'])==64
    pins=json.loads((data/'treepin.json').read_bytes())
    cross=json.loads((r/'cross'/'angle.json').read_bytes())
    assert cross['charts']==64 and cross['residual']==len(pins)==6
    assert cross['source']==info['source'] and cross['cover']==hashlib.sha256(regions).hexdigest()
    assert Q(cross['upper'])==TAU_HI and cross['scale']==1<<59 and cross['max_error_units']<600000
    leaves={tuple(t['region']):sorted(t['paths']) for t in info['regions']}
    options=((1,),(-2,-1,1,2),(-1,1),(-2,-1,1,2),(-1,1))
    assert set(leaves)==set(product(*options))
    assert sum(map(len,leaves.values()))==cross['leaves']==1118
    for paths in leaves.values():
        assert paths and all(set(x)<=set('01') and len(x)<=73 for x in paths)
        assert not any(y.startswith(x) for x,y in zip(paths,paths[1:]))
        assert sum(1<<(73-len(x)) for x in paths)==1<<73
    assert all(path in leaves[tuple(reg)] for reg,path,w,a in pins)
    for item in cross['candidates']:
        b=item['coordinate_femtounits']
        assert len(b)==6 and all(type(k)==int and 0<=Q(k,10**15)<=Q(1,8000) for k in b)
        weighted=sum(a*k for a,k in zip((27,35,65,15,25,5),b))
        assert abs(weighted-10*item['dev_femtounits'])<=172
    assert len(set(v[1]for v in pins))==6 and {v[1]for v in pins}=={v['path']for v in cross['candidates']}
    assert all(reg==[1,-2,1,-2,1] and len(a)==6 and 0<=w<1200000000 and all(0<=z<=125000000 for z in a)
               for reg,p,w,a in pins)
    radius=Q(1,2000)
    assert max(Q(z,10**12) for _,_,_,a in pins for z in a)<radius
    assert tuple(Q(k) for t in json.loads((r/'tree'/'score3'/'fixedp3.json').read_bytes())['angle'] for k in t)==THREE
    V,d=dense(json.loads(poly))
    center=[ex.roots(v,j==1)for u in zip(THREE[:3],THREE[3:])for j,v in enumerate(u)]
    T=ex.derivatives(V,d,center)
    assert TAU_LO<T()==score(THREE)<TAU_HI
    assert (T()*10**20).__floor__()==cross['reference_floor_1e20']
    I=range(6)
    g=max(abs(T(i))for i in I)
    H=[[T(i,j)for j in I]for i in I]
    assert H==list(map(list,zip(*H)))
    h=ex.norm(ex.inverse(H,True))
    m3=max(sum(abs(T(i,j,k))for j in I for k in I)for i in I)
    m4=Q(*ex.absbound(V,d))
    assert g<Q('1e-8') and h<22 and m3<12 and m4<34000
    eta=12*radius+17000*radius**2
    assert eta==Q('.01025') and 22*eta<1
    rmax=22*Q('1e-8')/(1-22*eta)
    assert rmax<Q('3e-7')
    # Coordinatewise edge derivative bounds in (gamma_1, 4 beta_1, ...).
    assert Q(29,4)<Q('2.7')**2
    lip=sum(Q(v) for v in ('2.7','3.5','6.5','1.5','2.5','0.5'))
    assert lip==Q('17.2')
    err=Q('0.000006')
    assert lip*rmax<err
    assert Q('.79377')-err>TAU_HI+Q('.00136')
    assert Q('.79377')>TAU_HI+Q('.00137')
    assert Q(96,200)==Q('.48')<Q('.515')<TAU_LO
    assert 3*(TAU_HI-Q('.62090')+err)<Q('.515')
    print('Tree: all six optimality boxes, component radius <= 0.000125; six negative pivots.')
    print('Reference gradient, inverse norm, M3, M4:',*[ex.fmt(q) for q in (g,h,m3,m4)])
    print('Displacement bound:',ex.fmt(rmax))
    print('PASS global maximizer enclosure and uniform edge bound for all cubic graphs.')

if __name__=='__main__':
    check(root)
