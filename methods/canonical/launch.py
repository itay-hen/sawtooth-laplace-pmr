from pathlib import Path
import subprocess,random,sys,time
from concurrent.futures import ThreadPoolExecutor
cases=[(4,2,1),(6,3,4),(4,4,2),(8,8,2),(16,16,2),(32,32,2),(64,64,2),(16,16,4),(128,128,2),(16,16,6),(16,16,8)]
def run(task):
 m,j,r=task
 L,N,B=cases[j]
 steps=dict(hen=60000,cycle=60000,local=60000,bridge=60000,heat=60032)[m]
 seed=2980010+1000*j+100*['hen','cycle','local','bridge','heat'].index(m)+r
 out=Path('prod')/f'{m}_{j}_{r}.dat'
 if out.exists():return
 args=[f'./{m}',L,N,B,0.6,0.45,seed,80,steps,.65 if m=='cycle' else 2]
 t=time.time()
 v=subprocess.run(list(map(str,args)),capture_output=True,text=True)
 out.with_suffix('.log').write_text(' '.join(map(str,args))+'\n'+v.stderr+'\nwall '+str(time.time()-t)+'\n')
 v.check_returncode()
 assert len(v.stdout.splitlines())==80
 out.write_text(v.stdout)
if __name__=='__main__':
 tasks=[(m,j,r) for m in sys.argv[1:] for j in range(11 if m not in ['hen','heat'] else 9) for r in range(10)]
 random.Random(1723).shuffle(tasks)
 with ThreadPoolExecutor(7) as t:list(t.map(run,tasks))
