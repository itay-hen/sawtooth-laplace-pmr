from run import cases
from pathlib import Path
import numpy as np, json
def results(key,method):
 names=sorted(Path('data').glob(key+'_'+method+'_*.txt'))
 assert len(names)==6
 x=np.stack([np.loadtxt(f) for f in names])
 params=[json.loads(f.with_suffix('.json').read_text()) for f in names]
 n=params[0]['args'][8];T=len(names)*x.shape[1]*n;time=x[:,:,9].sum()
 # m, occupancy, m=0 indicator
 y=x[:,:,[1,3,6]]
 mu=y.mean((0,1))
 errchain=y.mean(1).std(0,ddof=1)/np.sqrt(len(names))
 def se(k):
  z=y.reshape(len(names),-1,k,3).mean(2)
  return np.linalg.norm(z.std(1,ddof=1),axis=0)/(len(z)*np.sqrt(z.shape[1]))
 se0,se4,se8=se(1),se(4),se(8 if y.shape[1]%8==0 else 6)
 s=np.maximum.reduce([se0,se4,se8,errchain])
 # split-Rhat based on original block averages
 z=y.reshape(12,-1,3);W=z.var(1,ddof=1).mean(0)
 with np.errstate(divide='ignore',invalid='ignore'):
  rh=np.sqrt(1-1/z.shape[1]+z.mean(1).var(0,ddof=1)/W)
 lag=[np.mean([np.corrcoef(col[:-1],col[1:])[0,1] for col in a.T]) for a in y[:,:,:2].transpose(2,1,0)]
 return dict(mu=mu,se=s,time=time,n=T,rate=1e6*time/T,wall=sum(p['wall'] for p in params),acc=x[:,:,8].mean(),q=x[:,:,7].mean(),seam=x[:,:,5].mean(),rh=rh,lag=np.array(lag),v=s**2*time,bs=se0**2*time,chains=y.mean(1))
if __name__=='__main__':
 for a,l,n,b,p,c in cases:
  if len(list(Path('data').glob(a+'*.txt')))!=12:continue
  d=results(a,'pmr');e=results(a,'cycle')
  print(a,l,n,b)
  for key,v in zip(('pmr','cycle'),(d,e)):
   print(key,' '.join('%.6g(%.2g)'%p for p in zip(v['mu'],v['se'])), 'sec %.3g us %.3g acc %.3f q %.3g'%(v['time'],v['rate'],v['acc'],v['q']), 'rhat',v['rh'][:2].round(3),'lag',v['lag'].round(2))
  print('sigma', ((d['mu']-e['mu'])/np.hypot(d['se'],e['se']))[:2].round(2),'ratio', (d['v'][:2]/e['v'][:2]).round(2),'1blk', (d['bs'][:2]/e['bs'][:2]).round(2))
