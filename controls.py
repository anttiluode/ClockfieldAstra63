"""Cross-check inertia, mass signs, boundary localization and clock congruence."""
from wall import *
import csv
field=np.load('field.npy')
r,u=sample(field,20)
rng=np.random.default_rng(20261213)
g=np.exp(1j*rng.uniform(-np.pi,np.pi,u.shape))
mass=np.where(r<6.4,-.8,.8)
for q,expected in [(1,0),(2,1),(-2,-1)]:
    U=links(u,q=q)
    G=(U[0]*g[:,:-1]*g[:,1:].conj(),U[1]*g[:-1]*g[1:].conj())
    assert measure(r,G)==measure(r,U)==measure(r,U,dense=True)==expected
    assert inertia(U,abs(mass))[0]==r.size
    H=inertia(U,mass,'matrix')
    # c = sqrt(W) for the leading second-order part of the June field.
    S=np.repeat(np.sqrt(1+.5*abs(u.ravel())**2),2)
    assert (eigvalsh(S[:,None]*H*S[None,:])<0).sum()==r.size+expected
    print('q, index, dense min abs eigenvalue:',q,expected,inertia(U,mass,True)[1])
# Locate the state at a crossing independently from the Schur test.
for q in (1.45,1.55):
    H=inertia(links(u,q=q),mass,'matrix')
    w,z=np.linalg.eigh(H)
    j=np.argmin(abs(w))
    P=(abs(z[:,j])**2).reshape(*r.shape,2).sum(axis=2)
    print('q, signed closest eigenvalue, mean radius, probability in wall strip |r-6.4|<1.6:',
          q,w[j],(P*r).sum(),P[abs(r-6.4)<1.6].sum())
# Directly on the original mesh, no field interpolation or rim extension.
r=np.hypot(*np.meshgrid(*[np.linspace(-8,8,128)]*2))
for q in [1,2]:
    U=links(field,q=q)
    for R in [6.,6.4]:
        print('native grid q radius flux index',q,R,flux(U).sum(),measure(r,U,radius=R),flush=True)
