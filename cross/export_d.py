"""Export the fixed-angle tables to the second arithmetic implementation.
Run with the path to a completed tree directory."""
from pathlib import Path
import os,sys,hashlib
from argparse import ArgumentParser
a=ArgumentParser()
a.add_argument("root",type=Path,help="Directory containing the compiled tree verifier")
args=a.parse_args()
P=args.root.resolve()
assert (P/'compact3.py').exists() and __debug__
os.chdir(P)
sys.path.insert(0,str(P))
import compact3 as orig
import numpy as np
import json
out=Path(__file__).resolve().parent/'intermediate'
out.mkdir(exist_ok=True)
obj=orig.jread(P/'score3'/'fixedp3.json')
(out/'parameters.json').write_text(json.dumps(obj))
(out/'parents.json').write_text(json.dumps(orig.catalogue()))
buf=np.empty((1000000,16),np.uint8)
for i in range(123):
    z=orig.gen(i,buf)
    d,j=orig.cutlabels(i,z,(16,8,4,1),obj)
    c,rad=orig.compute(i,orig.treeparam(),z)
    np.savez_compressed(out/('%03d.npz'%i),H=z['core'],E=z['ext'],ptr=z['index'],d=d,potential=j,c=c,rad=rad)
    if i%20==0:print(i,c.shape,flush=True)
print("EXPORTED")
