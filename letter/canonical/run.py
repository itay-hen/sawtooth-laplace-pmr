import subprocess,os,concurrent.futures as cf,numpy as np
os.makedirs('data',exist_ok=True)
cases=[(4,2,1),(4,4,2),(6,3,2),(6,3,4),(16,8,2)]+[(L,L,2) for L in (8,16,32,64,128,256,512,1024)]+[(128,128,b) for b in (1,3,4,5,6)]
jobs=[]
for i,(L,N,b) in enumerate(cases):
 for r,p in enumerate([.54,.72,.58,.76]):
  jobs.append((f'size{i:02d}_{r}',L,N,b,.6,.45,5671+79*i+20000*r,80,50000 if L<256 else 120000,p))
for n in [4,8]:
 x,w=np.polynomial.legendre.leggauss(n)
 for i,t in enumerate(x):
  for r,p in enumerate([.56,.74,.6,.7]):
   jobs.append((f'int{n}_{i}_{r}',128,128,2,.6,.225*(t+1),173+20000*n+123*i+8111*r,60,40000,p))
def run(job):
 name,*a=job
 target=f'data/{name}.dat'
 if os.path.exists(target):return
 with open(target+'.tmp','w') as f:subprocess.run(['./gas']+list(map(str,a)),stdout=f,check=True)
 os.rename(target+'.tmp',target)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(7) as e:list(e.map(run,jobs))
