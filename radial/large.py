import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from vortex import radial_vortex,radial_modes
import numpy as np
for tau in [.205,.21]:
 for R in [4096,8192]:
  z=radial_modes(radial_vortex(tau,R,.05),1)
  print(tau,R,.05,np.sqrt(z['omega2'][0]/z['threshold2']))
