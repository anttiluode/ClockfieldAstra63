"""Compile the direct solver and measure real detector traces."""
from packets import stats, np, pi, csv
from concurrent.futures import ThreadPoolExecutor
from subprocess import check_output,run
from pathlib import Path
import os,io
exe=Path('pulse.exe' if os.name=='nt' else 'pulse').resolve()
def case(params):
    k,eps,K,n,w=params
    def solve(d):
        t,x,y=np.loadtxt(io.BytesIO(check_output([str(exe),*map(str,(k,eps,K,d,n,w))]))).T
        return t,x+1j*y
    t,p=solve(1)
    _,m=solve(-1)
    _,pair=solve(0)
    sel=abs(t-pi)<.40
    norm=lambda z:np.linalg.norm(z[sel])
    row=dict(kappa=k,eps=eps,K=K,n=n,w=w,**stats(t,p,m,k,w),
             pair_power=norm(pair)**2/(norm(p)**2+norm(m)**2),
             departure=norm(pair-p-m)/(norm(p)+norm(m)))
    return row
if __name__=='__main__':
    run(['g++','-std=c++17','-O3','nonlinear.cpp','-o',str(exe)],check=True)
    cases=[(k,.0001,36,512,1) for k in (0,1/3,.5,1)]+[(.5,.0001,36,512,-1)]
    cases+=[(k,e,36,n,1) for k in (1/3,.5) for e,n in ((.001,512),(.005,512),(.0001,768),(.005,768))]
    with ThreadPoolExecutor(4) as pool,open('nonlinear.csv','w',newline='') as f:
        for i,row in enumerate(pool.map(case,cases)):
            if not i:
                writer=csv.DictWriter(f,fieldnames=row);writer.writeheader()
            writer.writerow(row);f.flush()
            print(row,flush=True)
