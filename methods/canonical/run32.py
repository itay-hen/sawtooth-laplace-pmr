"""Independent check of the 32-cell comparison. Run after bash trial_build.sh."""
from trial_run import execute
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
if __name__=='__main__':
 Path('check32').mkdir(exist_ok=True)
 jobs=[(f'check32/{p}_{r}',['./trial',32,32,2,21150000+1000*p+r,170,32768,p,2,64]) for p in (0,1) for r in range(32)]
 random.Random(77920).shuffle(jobs)
 with ThreadPoolExecutor(7) as pool:list(pool.map(execute,jobs))
