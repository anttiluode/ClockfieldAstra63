"""Extract SO(2) links from mixed nearest-neighbor response blocks."""
from wall import *
import original

def frames(z):
    x,y=z.real,z.imag
    d=1+abs(z)**2
    # Unit tangent vectors along stereographic x and y on S^2.
    e=np.stack([1-2*x*x/d,-2*x*y/d,-2*x/d],axis=-1)
    f=np.stack([-2*x*y/d,1-2*y*y/d,-2*y/d],axis=-1)
    return np.stack([e,f],axis=-1)

def polar_links(field,kappa=.5):
    E=frames(np.sqrt(kappa)*field)
    def edge(a,b):
        # Minus the mixed Hessian of 1 - n_i dot n_j in orthonormal coordinates.
        M=a.swapaxes(-1,-2)@b
        assert np.min(np.linalg.det(M))>0
        L,_,R=np.linalg.svd(M)
        rot=L@R
        return rot[...,0,0]+1j*rot[...,1,0]
    return edge(E[:,:-1],E[:,1:]),edge(E[:-1],E[1:])

def local_force(u):
    b=abs(u)**2
    return (1+.5*b)**2*original.lap(u)-(b-original.m2_field(True))*u-original.mu*original.biharm(u)

def check_native(u):
    # Central-difference columns at every interior horizontal & vertical edge.
    # A 5x5 coloring isolates one source per stencil.
    h=1e-5
    worst=0.
    yy,xx=np.indices(u.shape)
    for i in range(5):
        for j in range(5):
            src=(yy%5==i)&(xx%5==j)&(~original.clamp)
            for direction in [1,1j]:
                delta=h*direction*src
                col=(local_force(u+delta)-local_force(u-delta))/(2*h)
                expected=(1+.5*abs(u)**2)**2/original.dx**2+8*original.mu/original.dx**4
                for ax in [0,1]:
                    mask=np.roll(src,-1,ax)&(~original.clamp)
                    worst=max(worst,np.max(abs(col[mask]/direction/expected[mask]-1)))
    return worst

if __name__=='__main__':
    u=np.load('field.npy')
    err=check_native(u)
    print('Native nearest-neighbor block max relative error vs positive scalar identity',err)
    assert err<1e-7
    r,f=sample(u,48)
    U=polar_links(f)
    err=max(np.max(abs(a-b)) for a,b in zip(U,links(f,q=2)))
    print('Sphere mixed Hessian polar link error vs q=2',err)
    assert err<1e-12
    native=tuple(np.ones_like(a) for a in U)
    print('Wall index from native polar links',measure(r,native))
    print('Wall index from sphere polar links',measure(r,U))
    assert (measure(r,native),measure(r,U))==(0,1)
