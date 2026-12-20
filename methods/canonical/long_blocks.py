"""Within-chain blocking diagnostics for the independent repeat at L=32."""
import csv,numpy as np
from scipy.stats import f
rows=[]
for policy in (0,1):
 a=np.stack([np.loadtxt(f'check32/{policy}_{i}.dat')[10:] for i in range(32)])
 assert a.shape==(32,160,11)
 x=a[:,:,[1,3,5,3]].copy()
 x[:,:,3]-=x[:,:,2]
 between=x.mean(1).std(0,ddof=1)/np.sqrt(32)
 for b in (1,4,8,20,40,80):
  B=160//b
  batch=x.reshape(32,B,b,4).mean(2)
  se=np.sqrt(batch.var(1,ddof=1).mean(0)/(B*32))
  for j,name in enumerate(['m','D','A','D-A']):
   v=(between[j]/se[j])**2
   rows.append([policy,name,b,32768*b,B,between[j],se[j],v,f.sf(v,31,32*(B-1))])
   if j==2:print('policy and blocks, between, within (1e-5), variance ratio, nominal Gaussian F tail', policy,b,between[j]*1.e5,se[j]*1.e5,v,rows[-1][-1])
with open('long_blocks.csv','w',newline='') as stream:
 w=csv.writer(stream)
 w.writerow('policy observable blocks attempts batches_per_chain between within variance_ratio F_tail_if_iid_gaussian'.split())
 w.writerows(rows)
np.testing.assert_allclose([r[6]*1.e5 for r in rows if r[1]=='A' and r[2]>=20],[6.687,6.687,7.619,6.614,6.672,6.808],atol=.0006)
