import numpy as np,subprocess
from scipy.linalg import expm_frechet
for alpha in (1,2):
 p=subprocess.run(['./weights',str(alpha)],capture_output=True,check=True,text=True)
 print(p.stderr.strip())
 err=[]
 for line in p.stdout.splitlines():
  x=np.fromstring(line,sep=' ');q=int(x[2]);D=x[3::2];S=x[4::2]
  T=-np.diag(D)+np.diag(np.ones(q),1)
  E,G=expm_frechet(3*T,np.diag(S))
  err.append([abs(np.exp(x[0])/E[0,-1]-1),abs(x[1]-G[0,-1]/E[0,-1])])
 print('max DD relative, max derivative abs',np.max(err,0))
 assert np.max(err)<5e-10
