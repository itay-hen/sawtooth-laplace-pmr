# Independent longer comparison to probe the statistical cost ratio.
from launch import cases
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,random
def run(t):
 j,m,r=t
 L,N,B=cases[j];seed=8640000+j*100+30*(m=='local')+r
 f=Path(f'repeat/{j}_{m}_{r}.dat')
 if f.exists():return
 args=['./'+m,L,N,B,.6,.45,seed,120,150000,.65 if m=='cycle' else 2]
 p=subprocess.run(list(map(str,args)),text=True,capture_output=True,check=True)
 f.with_suffix('.log').write_text(' '.join(map(str,args))+'\n'+p.stderr)
 f.write_text(p.stdout)
if __name__=='__main__':
 Path('repeat').mkdir(exist_ok=True)
 tasks=[(j,m,r) for j in [6,8,10] for m in ['local','cycle'] for r in range(16)]
 random.Random(814).shuffle(tasks)
 with ThreadPoolExecutor(8) as ex:list(ex.map(run,tasks))
