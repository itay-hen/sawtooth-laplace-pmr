import numpy as np,glob
from run import cases
from scipy.stats import t
def read(label):
 x=np.array([np.loadtxt(s) for s in sorted(glob.glob('data/'+label+'_*.dat'))])
 assert x.shape[0]==4
 return x
def stats(x):
 # larger of between-chain and within-chain block errors
 u=x.mean(1);z=u.mean(0);err=u.std(0,ddof=1)/2
 blk=x.std(1,ddof=1)/np.sqrt(x.shape[1]);se=np.sqrt(np.sum(blk**2,axis=0))/4
 return z,np.maximum(se,err)
def estimate(n):
 x,w=np.polynomial.legendre.leggauss(n)
 a=[];err=[]
 for j in range(n):
  d=read(f'int{n}_{j}');m,e=stats(d[:,:,8]*2/d[:,:,4]/128)
  a.append(m);err.append(e)
 return .225*w@a,.225*np.linalg.norm(w*err)
if __name__=='__main__':
 print('L N B m se atom se cross se P0 se acc se')
 for i,c in enumerate(cases):
  x=read(f'size{i:02d}');m,err=stats(x[:,:,8:13])
  print(*c,*['%.7g %.2g'%p for p in zip(m,err)])
 for n in [4,8]:print('int',n,*estimate(n))
