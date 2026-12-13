"""Wilson mass wall on an open square. Counts by Hermitian block inertia."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import solve, eigvalsh
from scipy.ndimage import map_coordinates

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
TX=-Z@(np.eye(2)-X)/2
TY=-Z@(np.eye(2)-Y)/2

def sample(field,n):
    x=np.linspace(-8,8,n)
    xx,yy=np.meshgrid(x,x)
    rr=np.hypot(xx,yy)
    u=map_coordinates(field,[(yy+8)*(len(field)-1)/16,(xx+8)*(len(field)-1)/16],order=1)
    # Exact continuation of the clamped boundary through the regulator buffer.
    u[rr>6]=np.exp(1j*np.arctan2(yy,xx))[rr>6]
    return rr,u

def links(u,tau=.5,q=1):
    def link(a,b):
        return np.exp(-1j*q*np.angle(1+tau*a.conj()*b))
    return link(u[:,:-1],u[:,1:]),link(u[:-1],u[1:])

def flux(U):
    x,y=U
    return -np.angle(x[:-1]*y[:,1:]*np.conj(x[1:]*y[:,:-1]))/(2*np.pi)

def inertia(U,mass,dense=False):
    """Count negative eigenvalues. All intermediate Schur blocks must be nonsingular."""
    x,y=U
    n=len(mass)
    H=np.zeros((2*n*n,2*n*n),complex) if dense else None
    off=None
    count=0
    margin=np.inf
    for i in range(n):
        S=np.kron(np.diag(mass[i]+2),Z)
        A=np.kron(np.diag(x[i],1),TX)
        S=S+A+A.conj().T
        if dense:
            j=2*n*i
            H[j:j+2*n,j:j+2*n]=S
            if i:
                H[j-2*n:j,j:j+2*n]=off
                H[j:j+2*n,j-2*n:j]=off.conj().T
        elif i:
            S-=off.conj().T@solve(prev,off,assume_a='her')
            S=(S+S.conj().T)/2
        if not dense:
            ev=eigvalsh(S)
            count+=int((ev<0).sum())
            margin=min(margin,np.min(abs(ev)))
            prev=S
        if i<n-1:
            off=np.kron(np.diag(y[i]),TY)
    if dense:
        if dense=="matrix": return H
        ev=eigvalsh(H)
        return int((ev<0).sum()),float(min(abs(ev)))
    if margin<1e-10:
        raise ArithmeticError('near-singular Schur pivot')
    return count,float(margin)

def measure(rr,U,m=.8,radius=6.4,dense=False):
    mass=np.where(rr<radius,-m,m)
    return inertia(U,mass,dense)[0]-rr.size
