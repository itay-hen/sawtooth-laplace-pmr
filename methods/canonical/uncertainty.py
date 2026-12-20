from metrics import stats
from pathlib import Path
import numpy as np
rng=np.random.default_rng(297150)
for j in [6,8,4,7,9,10]:
 print('case',j)
 for m in ['cycle','local','bridge','heat','hen']:
  if j>8 and m in ('heat','hen'):continue
  v=stats(m,j)
  g=v['raw'][:,:,[1,3]].reshape(100,8,2).mean(1)
  x=g[rng.integers(100,size=(5000,100))]
  times=[]
  for h in range(5):
   f=Path(f'clock/{m}_{j}_{h}.txt')
   steps=int(f.read_text().splitlines()[0].split()[-2])
   times.append(np.mean(np.loadtxt(f)[:,9])/steps)
  u=np.median(times)*(60032 if m=='heat' else 60000)*800
  y=u*x.var(1,ddof=1)/100
  if m=='cycle':ref=y
  else:print(m,np.quantile(y/ref,[.025,.5,.975],axis=0).round(3).T)
