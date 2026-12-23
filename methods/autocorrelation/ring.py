import subprocess,random,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
pts=[(L,2) for L in(16,32,64,128,256)]+[(16,b) for b in(1,3,4,5,6,8)]+[(32,4),(64,4)]
def run(t):
    p,L,b,r=t;f=Path(f'ring/{p}_{L}_{b}_{r}.dat')
    if f.exists():return
    n=240000 if b>=6 else 60000
    a=[f'src/{p}',L,L,b,.6,.45,52000000+100000*['cycle','bridge','local'].index(p)+1000*pts.index((L,b))+r,80,n,.65 if p=='cycle' else 2]
    z=subprocess.run(list(map(str,a)),capture_output=True,text=True,check=True);assert len(z.stdout.splitlines())==80
    f.write_text(z.stdout)
T=[(p,L,b,r) for p in('cycle','bridge','local') for L,b in pts for r in range(16)]
random.Random(5).shuffle(T);t=time.time()
with ThreadPoolExecutor(7) as e:list(e.map(run,T))
print('ring',time.time()-t)
