"""Reproduce the radial Clockfield audit. Run with Python, numpy and scipy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from vortex import radial_vortex,radial_modes,MU2,LAM
import numpy as np
from scipy.optimize import brentq
def tail(tau):
    t=tau*MU2/LAM
    return (4*t-2)/(1+t)
def shoot(tau,R,h):
    p=radial_vortex(tau,R,h)
    r=p['r'];b=p['f']**2
    F=(1+tau*b)*(MU2-LAM*b)
    Fp=tau*MU2-LAM-2*tau*LAM*b
    V=1/r**2-F-2*b*Fp-2*MU2*(1+tau*b)**5/(1+tau*MU2/LAM)**4
    # Propagate radial flux at threshold with regular origin. Match at R/2.
    u=1.;q=0.;nodes=[]
    for x,v in zip(r[:len(r)//2],V):
        q+=h*x*v*u
        un=u+h*q/(x+h/2)
        if un*u<0:nodes.append(x+h*u/(u-un))
        u=un
    return q+np.sqrt(max(0,tail(tau)))*(u-h*q/(x+h/2)/2), nodes,V[len(r)//2]*r[len(r)//2]**2
print('tau R dr frequency ratios to radial continuum edge')
for tau in [0,.05,.1,.18,.19642857142857145,.2,.205,.21,.4]:
    for R,h in [(16,.025),(128,.025),(1024,.025),(1024,.0125)]:
        p=radial_vortex(tau,R,h)
        z=radial_modes(p,4)
        print(tau,R,h,*['%.10f'%v for v in np.sqrt(z['omega2']/z['threshold2'])])
print('tau predicted tail, observed tail, predicted threshold node spacing ratio, observed node radii')
for tau in [0,.05,.1,.18,.2,.4]:
    _,nodes,v=shoot(tau,2048,.025)
    print(tau,tail(tau),v,np.exp(np.pi/np.sqrt(-tail(tau))) if tail(tau)<0 else None,nodes)
print('R dr estimated last mode crossing via exterior power-law matching at R/2')
for R,h in [(128,.025),(256,.025),(512,.025),(512,.0125),(1024,.0125)]:
    print(R,h,brentq(lambda t:shoot(t,R,h)[0],.197,.23,xtol=1e-9))
