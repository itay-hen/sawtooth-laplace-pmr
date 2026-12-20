from launch import cases
from pathlib import Path
import os,random,subprocess
def jobs():
 for j,(L,N,B) in enumerate(cases):
  for m in ('hen','heat','cycle','bridge','local'):
   if j>8 and m in ['hen','heat']:continue
   yield j,m,L,N,B
if __name__=='__main__':
 os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
 Path('clock').mkdir(exist_ok=True)
 tasks=[(j,m,L,N,B,h) for j,m,L,N,B in jobs() for h in range(5)]
 random.Random(81234).shuffle(tasks)
 for j,m,L,N,B,h in tasks:
  f=Path(f'clock/{m}_{j}_{h}.txt')
  if f.exists(): continue
  steps=8192 if m in ['hen','heat'] else 24576
  args=list(map(str,['./'+m,L,N,B,.6,.45,6800100+10000*j+100*['hen','cycle','local','bridge','heat'].index(m)+h,20,steps,.65 if m=='cycle' else 2]))
  z=subprocess.run(args,check=True,capture_output=True,text=True)
  f.write_text('# '+' '.join(args)+'\n'+z.stdout)
