import subprocess,os,time,sys,concurrent.futures as cf,zlib
def run(job):
    label,L,B,e,g,v,m,r,warm,nb,ns=job
    key=f'{label}_{L}_{B}_{e}_{g}_{v}_{m}_{r}'
    path=f'data/{key}.dat'
    seed=zlib.crc32(key.encode())
    if os.path.isfile(path):return
    start=time.monotonic()
    with open(path+'.tmp','w') as out:
        subprocess.run(['./sectors']+list(map(str,[L,B,e,g,v,m,seed,warm,nb,ns,r%2])),stdout=out,check=True)
    os.rename(path+'.tmp',path)
    with open('timing.txt','a') as f:print(key,time.monotonic()-start,file=f)
def batch(jobs,n=7):
    with cf.ThreadPoolExecutor(n) as ex:list(ex.map(run,jobs))
if __name__=='__main__':
 jobs=[]
 for B in [128,256]:
  for mu in [.96,.98]:
   for r in range(8):jobs.append(('sector',4,B,.6,.45,2,mu,r,3200,20,800))
 batch(jobs,5)
