from pathlib import Path
import numpy as np,subprocess as sp,io,os
from concurrent.futures import ThreadPoolExecutor
exe=Path('pulse.exe' if os.name=='nt' else 'pulse').resolve()
def trace(args):
    n,K,e,dir,sign,mask=args
    t,x,y=np.loadtxt(io.BytesIO(sp.check_output([str(exe),str(1/3),str(e),str(K),str(dir),str(n),'1',str(sign),str(mask)]))).T
    return t,x+1j*y
def tasks():
    for n in (512,768):
        for e in (.005,.0001,.001):
            for d in (1,0,-1):
                for sign in ([1,-1] if d!=-1 else [1]):
                    yield n,36,e,d,sign,0
        for mask in (3,1,2):
            for d in (0,1):
                yield n,36,.005,d,1,mask
        for K in (24,48):
            yield n,K,.005,0,1,0
if __name__=='__main__':
    sp.run(['g++','-O3','-std=c++17','nonlinear.cpp','-o',str(exe)],check=True)
    with ThreadPoolExecutor(5) as pool:
        for a,(t,u) in zip(tasks(),pool.map(trace,tasks())):
            np.savez('trace_'+'_'.join(map(str,a)),t=t,u=u)
            print(a,flush=True)
    # Longer records distinguish a finite-window mean from a persistent shift.
    with open('late.csv','w') as f:
        f.write('n,eps,s,real_over_eps\n')
        for n in (512,768):
            for e in (.0001,.005):
                raw=sp.check_output([str(exe),str(1/3),str(e),'36','0',str(n),'1','1','0','6.28'])
                t,x,_=np.loadtxt(io.BytesIO(raw)).T
                for target in (3.2,3.8,4.4,5.,5.6,6.2):
                    i=np.searchsorted(t,target)
                    f.write(f'{n},{e},{t[i]},{x[i]}\n')
