"""Linear wave packets, two real field components stored as one complex field."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from math import pi
import csv

def stats(t,p,m,kappa,winding=1):
    sel=abs(t-pi)<.40
    a,b=p[sel],m[sel]
    z=np.vdot(b,a)/np.linalg.norm(a)/np.linalg.norm(b)
    expected=2*winding*kappa/(1+kappa)
    return dict(angle_deg=np.angle(z,deg=True),theory_deg=np.angle(np.exp(2j*pi*expected),deg=True),
                error_deg=np.angle(z*np.exp(-2j*pi*expected),deg=True),
                coherence=abs(z),peak_s=t[sel][np.argmax(abs(a))],peak=max(abs(a)))

def run(kappa,K=36,dy=.0125,L=1.2,w=1,movie=False,ratio=.38):
    # Log-polar grid. W=(1+|phi|^2)^2, s=2t. Background exp(y+i*w*theta).
    N=round(L/dy)
    y=np.linspace(-L,L,2*N+1)
    dy=L/N
    r2=np.exp(2*y)
    # Finite angular Fourier series of a real, localized source.
    width=.16
    n=np.arange(-K-40,K+41)
    amp=np.exp(-.5*((n-K)*width)**2)+np.exp(-.5*((n+K)*width)**2)
    amp/=amp.sum()
    env=np.exp(-.5*K*y**2)
    env[[0,-1]]=0
    u=amp[:,None]*env
    # PDE in original field coordinates. No frame transport during readout.
    g=(4*kappa*r2/(1+kappa*r2))[1:-1]
    dt=ratio/(np.cosh(L)*np.sqrt(1/dy**2+(n[-1]/2)**2))
    steps=int(np.ceil((pi+.45)/dt))
    dt=(pi+.45)/steps
    fac=(dt*np.cosh(y[1:-1]))**2
    left=fac*(1/dy**2+g/(2*dy))
    right=fac*(1/dy**2-g/(2*dy))
    diag=fac*(-2/dy**2-n[:,None]**2+w*n[:,None]*g)
    def acc(v):
        return left*v[:,:-2]+right*v[:,2:]+diag*v[:,1:-1]
    # Two independent real time solutions packed as real/imag Fourier coefficients.
    # +/- initial velocities correspond to +/- signs of the imaginary coefficients.
    cur=u.astype(complex)
    prev=cur.copy()
    prev[:,1:-1]+=.5*acc(cur)+1j*dt*n[:,None]*u[:,1:-1]
    diag+=2
    t=np.arange(steps+1)*dt
    p=np.empty(len(t),complex); m=p.copy()
    det=np.exp(1j*pi*n)
    frames=[]
    times=set(np.rint(np.linspace(0,steps,241)).astype(int))
    for j in range(len(t)):
        p[j]=det@cur[:,N]
        m[j]=det@cur[:,N].conj()
        if movie and j in times:
            # One independent pulse for each propagation direction.
            f=np.zeros((2,2*N+1,512),complex)
            f[0][:,n]=cur.T
            f[1][:,n]=cur.conj().T
            frames.append((np.fft.ifft(f,axis=2)*512).astype(np.complex64))
        prev[:,1:-1]=acc(cur)-prev[:,1:-1]
        prev,cur=cur,prev
    if movie: np.savez('frames.npz',f=frames,y=y,t=t[sorted(times)],trace=p+m,clock=t)
    return dict(kappa=kappa,K=K,dy=dy,L=L,w=w,dt=dt,**stats(t,p,m,kappa,w)),(t,p,m)

if __name__=='__main__':
    rows=[]
    for args in [(k,36) for k in (0,.1,.2,1/3,.5,1,2)]+[(.5,12),(.5,24),(.5,60),(.5,36,.025),(.5,36,.00625),(.5,36,.0125,1.6),(.5,36,.0125,1.2,-1)]:
        row,_=run(*args)
        print(args,row['angle_deg'],row['error_deg'],row['coherence'],flush=True)
        rows.append(row)
    with open('linear.csv','w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0])
        out.writeheader();out.writerows(rows)
