import subprocess,os,time,sys,concurrent.futures as cf,zlib
def run(job):
    label,L,B,e,g,v,m,r,warm,nb,ns=job
    key=f'{label}_{L}_{B}_{e}_{g}_{v}_{m}_{r}'
    path=f'data/{key}.dat'
    seed=zlib.crc32(key.encode())
    if os.path.isfile(path):return
    start=time.monotonic()
    with open(path+'.tmp','w') as out:
        subprocess.run(['./worm2']+list(map(str,[L,B,e,g,v,m,seed,warm,nb,ns,r%2])),stdout=out,check=True)
    os.rename(path+'.tmp',path)
    with open('timing.txt','a') as f:print(key,time.monotonic()-start,file=f)
def batch(jobs,n=7):
    with cf.ThreadPoolExecutor(n) as ex:list(ex.map(run,jobs))
if __name__=='__main__':
    jobs=[('pilot',12,48,.6,.45,v,m,r,12000,20,3000) for v in [2,1.8,1] for m in [.30,.34,.38,.42,.46,.5,.54,.58,.62,.66,.70,.74] for r in range(2)]
    batch(jobs)
