from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
def run(j):
 m='heat' if j<16 else 'cycle'
 f=Path(f'recheck/{m}_{j}.dat')
 if f.exists(): return
 args=[f'./{m}',16,16,4,.6,.45,7390650+j,96,120064 if m=='heat' else 60000,2 if m=='heat' else .65]
 p=subprocess.run(list(map(str,args)),capture_output=True,text=True,check=True)
 f.with_suffix('.log').write_text(' '.join(map(str,args))+'\n'+p.stderr)
 f.write_text(p.stdout)
if __name__=='__main__':
 Path('recheck').mkdir(exist_ok=True)
 with ThreadPoolExecutor(7) as ex:list(ex.map(run,range(26)))
