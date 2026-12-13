from split import *
def delayed(args):
    n,delay,e,mask,sign,tiny=args
    t,x,y=np.loadtxt(io.BytesIO(sp.check_output([str(exe),str(1/3),str(e), '36','0',str(n),'1',str(sign),str(mask),str(np.pi+delay+.45),str(delay),str(tiny)]))).T
    return t,x*e
def jobs():
    for n in (512,768):
        for d in (1.,2.,4.):
            for s in (1,-1):
                for tiny in (1e-5,-1e-5):
                    yield n,d,.0025,0,s,tiny
            for mask in (0,3):
                for e,s in [(1e-10,1),(.005,1),(.005,-1)]:
                    for tiny in (1e-5,-1e-5):
                        yield n,d,e,mask,s,tiny
if __name__=='__main__':
    sp.run(['g++','-O3','-std=c++17','nonlinear.cpp','-o',str(exe)],check=True)
    with ThreadPoolExecutor(5) as pool:
        for a,(t,u) in zip(jobs(),pool.map(delayed,jobs())):
            np.savez('delay_'+'_'.join(map(str,a)),t=t,u=u)
            print(a,flush=True)
