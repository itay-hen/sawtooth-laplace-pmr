from pathlib import Path
import numpy as np
from launch import cases
rng=np.random.default_rng(92965)
for j in [6,8,10]:
 print('long repeat',cases[j])
 for m in ('cycle','local'):
  x=np.stack([np.loadtxt(f) for f in sorted(Path('repeat').glob(f'{j}_{m}_*.dat'))])
  assert x.shape==(16,120,10)
  a=x[:,:,[1,3]]
  se=[a.mean(1).std(0,ddof=1)/4]
  for k in (1,4,8,20):
   z=a.reshape(16,-1,k,2).mean(2)
   se.append(np.linalg.norm(z.std(1,ddof=1),axis=0)/16/np.sqrt(z.shape[1]))
  err=np.max(se,axis=0);avg=a.mean((0,1))
  w=a.reshape(32,60,2)
  rh=np.sqrt(1-1/60+w.mean(1).var(0,ddof=1)/w.var(1,ddof=1).mean(0))
  us=np.median([np.mean(np.loadtxt(f)[:,9])*1.e6/24576 for f in Path('clock').glob(f'{m}_{j}_*.txt')])
  print(m,avg,err,'rhat',rh,'half shift',(a[:,60:].mean((0,1))-a[:,:60].mean((0,1)))/(2*err))
  # Bootstrap whole chains and estimate variance across six 20-block batches per chain
  vals=z.var(1,ddof=1)
  draws=vals[rng.integers(16,size=(10000,16))].mean(1)*us
  if m=='cycle':
   ext=draws;u=avg;s=err;v=us;vs=vals;wall=x[:,:,-1].sum()
  else:
   print('pull',(avg-u)/np.hypot(err,s),'cost max',us*err**2/(v*s**2),'production wall cost max',x[:,:,-1].sum()*err**2/(wall*s**2))
   print('cost 20',us*vals.mean(0)/(v*vs.mean(0)),'cluster boot interval',np.quantile(draws/ext,[.025,.975],axis=0))
