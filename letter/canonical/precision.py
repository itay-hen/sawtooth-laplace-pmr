"""Check uniformization error for the retained row approximation against Fourier sums."""
import numpy as np
from scipy.stats import poisson
for L in (4,6,64,256,1024):
 a=np.eye(1,L).ravel();f=0*a;H=[]
 for j in range(110):
  H.append(a+f);f+=.5*a;a=.25*(np.roll(a,1)+np.roll(a,-1))
 H=np.array(H);r=4-2*np.cos(2*np.pi*np.arange(L)/L)
 maxerr=0
 for x in np.geomspace(1e-5,1000,300):
  ref=np.fft.ifft(2/r+(1-2/r)*np.exp(-x*r)).real
  calc=H[-1].copy()
  if 4*x<=155:
   prob=np.exp(-4*x)
   for i in range(109):
    calc+=prob*(H[i]-H[-1])
    prob*=4*x/(i+1)
    if i>4*x and prob<1e-19:break
   if np.min(calc)<1e-9:
    corr=poisson.pmf(np.arange(450),4*x)@H[np.minimum(109,np.arange(450))]
    calc=np.where(calc<1e-9,corr,calc)
  maxerr=max(maxerr,np.max(abs(calc-ref)))
 assert maxerr<1e-12
 print(L,'max absolute deviation',maxerr)
