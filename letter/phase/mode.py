import subprocess,os,time,sys,concurrent.futures as cf,zlib
def run(job):
    label,L,B,e,g,v,m,r,warm,nb,ns=job
    key=f'{label}_{L}_{B}_{e}_{g}_{v}_{m}_{r}'
    path=f'data/{key}.dat'
    seed=zlib.crc32(key.encode())
    if os.path.isfile(path):return
    start=time.monotonic()
    with open(path+'.tmp','w') as out:
        subprocess.run(['./mode']+list(map(str,[L,B,e,g,v,m,seed,warm,nb,ns,r%2])),stdout=out,check=True)
    os.rename(path+'.tmp',path)
    with open('timing.txt','a') as f:print(key,time.monotonic()-start,file=f)
def batch(jobs,n=7):
    with cf.ThreadPoolExecutor(n) as ex:list(ex.map(run,jobs))

jobs=[]
for L in [8,16,32,48]:
 for m in [.378,.62,.834,.94,.98]:
    if m==.98 and L>16:continue
    if m==.94 and L>32:continue
    B=max(96,5*L) if m!=.98 else 192
    for r in range(4):jobs.append(('mode',L,B,.6,.45,2,m,r,4000,16,(8000 if m==.62 else (1200 if m<.9 else 480))))
for v in [1,2]:
 for r in range(4):jobs.append(('mode',3,64,.6,.45,v,.34,r,3000,24,4000))
batch(jobs,6)
