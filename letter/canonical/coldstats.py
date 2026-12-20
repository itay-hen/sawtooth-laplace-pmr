import glob,numpy as np
def cold(i):
 x=np.array([np.loadtxt(t) for t in sorted(glob.glob(f'data/cold{i}_*.dat'))])[:,:,[8,9,10,12]]
 assert x.shape==(8,100,4)
 err=[x.mean(1).std(0,ddof=1)/np.sqrt(8)]
 for k in (1,5,10):
  a=x.reshape((8,100//k,k,4)).mean(2)
  err.append(np.linalg.norm(a.std(1,ddof=1),axis=0)/(8*np.sqrt(a.shape[1])))
 return x.mean((0,1)),np.max(err,axis=0),np.array(err),x.mean(1)
if __name__=='__main__':
 for i in range(2):
  m,e,d,chains=cold(i)
  print('B',8+2*i,'mean',m,'SE',e,'by method',d,'chains',chains)
