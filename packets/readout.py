"""Recompute after split.py and delayed.py. Plot the actual receiver samples."""
from split import *
import csv

def get(n=768,K=36,e=.005,d=0,s=1,m=0):
    a=np.load('trace_'+'_'.join(map(str,(n,K,e,d,s,m)))+'.npz')
    t,u=a['t'],a['u']
    g=abs(t-np.pi)<.4
    return t[g],u[g]

def spec(t,x):
    f=np.fft.rfftfreq(len(t),t[1]-t[0])*2*np.pi
    b=2*abs(np.fft.rfft(x)/len(x))**2
    b[0]*=.5
    if len(t)%2==0:b[-1]*=.5
    np.testing.assert_allclose(b.sum(),np.mean(x*x),rtol=1e-10)
    return f,b

def band(t,x,K):
    f,b=spec(t,x)
    return [b[(f>=l*K)&(f<h*K)].sum()/b.sum() for l,h in [(0,.5),(.5,1.5),(1.5,2.5),(2.5,np.inf)]]

def split_table():
    with open('spectrum.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('n K eps mask signal mean_square mean dc_fraction low carrier second high low_hann second_hann pair_ratio'.split())
        for n in (512,768):
            for k,e,m in [(36,.0001,0),(36,.001,0),(36,.005,0),(36,.005,1),(36,.005,2),(36,.005,3),(24,.005,0),(48,.005,0)]:
                t,a=get(n,k,e,m=m)
                vec={'pair':a.real}
                ratio=''
                if k==36:
                    _,p=get(n,k,e,1,m=m)
                    vec.update(real=p.real,imag=p.imag)
                    ratio=np.linalg.norm(a)**2/(2*np.linalg.norm(p)**2)
                    if m==0:
                        _,op=get(n,k,e,-1)
                        assert np.max(abs(p-op.conj()))<1e-9
                        _,b=get(n,k,e,s=-1)
                        vec.update(even=(a+b).real/2,odd=(a-b).real/2)
                for label,x in vec.items():
                    H=band(t,x*np.hanning(len(x)),k)
                    out.writerow([n,k,e,m,label,np.mean(x*x),x.mean(),x.mean()**2/np.mean(x*x),*band(t,x,k),H[0],H[2],ratio if label=='pair' else ''])

def delta(n,d,e,mask,s):
    def get_delay(a):
        with np.load('delay_'+'_'.join(map(str,(n,d,e,mask,s,a)))+'.npz') as z:
            return z['t'],z['u']
    t,p=get_delay(1e-5)
    _,m=get_delay(-1e-5)
    win=abs(t-d-np.pi)<.4
    return (p-m)[win]/2e-5

def delay_table():
    with open('delayed.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('n delay mask write_amplitude fitted_lag fraction_explained blank_rms plus_power_ratio minus_power_ratio even_relative_change odd_relative_change'.split())
        for n in (512,768):
            for d in (1.,2.,4.):
                for m,e in ((0,.005),(0,.0025),(3,.005)):
                    blank=delta(n,d,1e-10,m,1)
                    a,b=[delta(n,d,e,m,s) for s in (1,-1)]
                    norm=lambda x:np.linalg.norm(x)/np.linalg.norm(blank)
                    with np.load(f'delay_{n}_{d}_{e}_{m}_1_1e-05.npz') as data:
                        dt=data['t'][1]
                    u=np.gradient(blank,dt)
                    diff=(a+b)/2-blank
                    lag=-np.dot(u,diff)/np.dot(u,u)
                    explained=1-(norm(diff+lag*u)/norm(diff))**2
                    out.writerow([n,d,m,e,lag,explained,np.mean(blank**2)**.5,norm(a)**2,norm(b)**2,norm((a+b)/2-blank),norm((a-b)/2)])
if __name__=='__main__':
    split_table()
    delay_table()
