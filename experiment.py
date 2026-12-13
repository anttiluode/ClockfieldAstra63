"""Numerics for the clockfield disk audit. Run from this directory."""
from wall import *
import csv
from pathlib import Path
import original

def contour(z):
    path=np.r_[z[0,:-1],z[:-1,-1],z[-1,:0:-1],z[:0:-1,0]]
    return np.angle(path.conj()*np.roll(path,-1)).sum()/(2*np.pi)

def gain_boundary(u,r,gain):
    # Identical on r<=4. Use a smooth interpolation to a changed clamp.
    t=np.clip((r-4)/2,0,1)
    return u*(1+(gain-1)*t*t*(3-2*t))

def sweep(field):
    rows=[]
    for n in (16,32,64,96):
        r,u=sample(field,n)
        flat=abs(u)
        for label,z,q in [('berry',u,1),('tangent',u,2),
                          ('reverse',u.conj(),2),('no_phase',flat,2),
                          ('low_rim',gain_boundary(u,r,.6),2),
                          ('high_rim',gain_boundary(u,r,2),1)]:
            U=links(z,q=q)
            fluxes=flux(U)
            rim=abs(z[0,0])
            expected=q*contour(z)*.5*rim**2/(1+.5*rim**2)
            result=measure(r,U)
            rows.append([n,label,q,round(contour(z)),expected,fluxes.sum(),
                         np.max(abs(fluxes)),int(np.floor(expected+.5)),result])
        print(n,rows[-6:],flush=True)
    with open('disk.csv','w',newline='') as f:
        csv.writer(f).writerows([['n','case','q','winding','continuum_flux','square_flux','max_plaquette_turns','aps','wall'],*rows])

def scan(field):
    rows=[]
    for n in (24,48,80):
        r,u=sample(field,n)
        for m,R in [(.8,6.4),(.6,6.4),(1.,6.4),(.8,6.)]:
            lo,hi=1.,2.
            def test(q):
                return measure(r,links(u,q=q),m,R)
            assert test(lo)==0 and test(hi)==1
            for _ in range(10):
                mid=(lo+hi)/2
                val=test(mid)
                assert val in (0,1)
                if val: hi=mid
                else: lo=mid
            rows.append([n,m,R,lo,hi])
            print(rows[-1],flush=True)
    with open('crossings.csv','w',newline='') as f:
        csv.writer(f).writerows([['n','mass','radius','q_left','q_right'],*rows])

if __name__=='__main__':
    field=original.run('dirac',True)['phi']
    print('original Q, core',original.net_interior_charge(field),original.core_pos(field))
    np.save('field.npy',field)
    sweep(field)
    scan(field)
