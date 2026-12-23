import subprocess,random,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P=['cycle','bridge','local'];pts=[(16,8,1000000),(16,6,500000),(128,2,400000),(256,2,400000),(64,4,300000)]
def run(t):
    p,(L,b,n),r=t;f=Path(f'ring2/{p}_{L}_{b}_{n}_{r}.dat')
    if f.exists():return
    a=[f'src/{p}',L,L,b,.6,.45,73000000+100000*P.index(p)+1000*[x[:2] for x in pts].index((L,b))+r,80,n,.65 if p=='cycle' else 2]
    z=subprocess.run(list(map(str,a)),capture_output=True,text=True,check=True);assert len(z.stdout.splitlines())==80
    f.write_text(z.stdout)
T=[(p,q,r) for p in P for q in pts for r in range(16) if q[:2] in ((16,8),(128,2),(256,2))]
T.sort(key=lambda t:(['cycle','local','bridge'].index(t[0]),t[1][:2]!=(256,2),t[1][:2]!=(128,2),t[2]));t=time.time()
with ThreadPoolExecutor(1) as e:list(e.map(run,T))
print('ring2 done',time.time()-t)
