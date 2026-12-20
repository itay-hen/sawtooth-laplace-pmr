from pathlib import Path
import numpy as np
from launch import cases
def stats(m,j):
 f=sorted(Path('prod').glob(f'{m}_{j}_*.dat'))
 x=np.stack([np.loadtxt(g) for g in f])
 M=len(x);n=len(x[0]);y=x[:,:,[1,3]]
 def se(k):
  z=y.reshape(M,-1,k,2).mean(2)
  return np.linalg.norm(z.std(1,ddof=1),axis=0)/M/np.sqrt(z.shape[1])
 chain=y.mean(1).std(0,ddof=1)/np.sqrt(M)
 err=np.maximum.reduce([se(1),se(4),se(8),chain])
 z=y.reshape(2*M,-1,2);W=z.var(1,ddof=1).mean(0)
 rh=np.sqrt(1-1/z.shape[1]+z.mean(1).var(0,ddof=1)/W)
 return dict(mu=y.mean((0,1)),err=err,se=se(1),raw=x,rh=rh,T=x[:,:,-1].sum(),a=x[:,:,8].mean(),mean=x[:,:,7].mean(),sd=np.sqrt(x[:,:,[2,4]].mean((0,1))-y.mean((0,1))**2))
if __name__=='__main__':
 for j,c in enumerate(cases):
  print(j,c)
  a=stats('cycle',j)
  for m in ['cycle','hen','bridge','local','heat']:
   if not list(Path('prod').glob(f'{m}_{j}_*.dat')):continue
   t=stats(m,j)
   print(m,len(t['raw']), t['mu'].round(6),t['err'].round(6),'pull',((t['mu']-a['mu'])/np.hypot(t['err'],a['err'])).round(2),'cost', (t['T']*t['err']**2/(a['T']*a['err']**2)).round(3),'A %.3f avg %.2f'%(t['a'],t['mean']),'rhat',t['rh'].round(3))
