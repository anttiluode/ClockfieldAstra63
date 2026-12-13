"""Hold the field and the continuum principal speed fixed. Change target curvature."""
from transport import *
import csv
field=np.load("field.npy")
with open("geometry.csv","w",newline="") as out:
    table=csv.writer(out)
    table.writerow(["n","kappa","flux","wall","bracket_low","bracket_high"])
    for n in (24,48,80):
        r,f=sample(field,n)
        def probe(k):
            # Operator receives rotations from frame derivatives only.
            A=polar_links(f,k)
            return flux(A).sum(),measure(r,A)
        for k in (0,.2,.3,.36,.5,1.):
            phi,index=probe(k)
            assert index==int(np.floor(.5+2*k/(1+k)))
            table.writerow([n,k,phi,index,None,None])
        lo,hi=.3,.36
        for _ in range(12):
            mid=(lo+hi)/2
            phi,index=probe(mid)
            if index: hi=mid
            else: lo=mid
        table.writerow([n,None,None,None,lo,hi])
        print(n,lo,hi,flush=True)
