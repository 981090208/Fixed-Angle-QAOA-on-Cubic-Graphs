"""From a clean source tree, build and run the cubic fixed-angle verification."""
from pathlib import Path
import os,sys,subprocess,shutil,time
directory=Path(__file__).resolve().parent
def build(cc):
    if not cc:
        cc=[os.environ.get('CC') or shutil.which('clang') or shutil.which('gcc') or 'cc']
    if Path(cc[0]).stem.endswith('zig') and len(cc)==1:cc.append('cc')
    for n in ['cone3','kernel3','polyconv','cubectl']:
        output=n+('.dll' if os.name=='nt' else '.so')
        cmd=cc+['-O3','-std=c11','-shared','-fPIC',n+'.c','-o',output]
        print(' '.join(cmd),flush=True);subprocess.run(cmd,cwd=directory,check=True)
def main():
    if not __debug__:raise SystemExit('Assertions required: remove the -O option.')
    if sys.byteorder!='little' or sys.maxsize<2**63-1:raise SystemExit('64-bit little-endian system required')
    tic=time.perf_counter()
    args=sys.argv[1:];local='--local' in args
    if local:args.remove('--local')
    if args!=['--built']:build(args)
    import compact3
    compact3.verify()
    if not local:
        import laurent,treepin,audit
        laurent.run()
        treepin.run()
        audit.audit()
        print('PASS: cubic fixed-angle certificate incl. all maximizing angles and equality case')
    else:print('PASS: explicit rational schedule, local inequalities only')
    print('elapsed seconds',round(time.perf_counter()-tic,2))
if __name__=='__main__':main()
