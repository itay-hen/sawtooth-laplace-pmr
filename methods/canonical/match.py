import numpy as np, subprocess,json
from pathlib import Path
for method in ['pmr','hen','trace','factor','cycle']:
 p=next(Path('data').glob(f'a_{method}_*.json'))
 r=subprocess.run(list(map(str,json.loads(p.read_text())['args'])),capture_output=True,text=True,check=True)
 y=np.loadtxt(r.stdout.splitlines())
 z=np.loadtxt(p.with_suffix('.txt'))
 assert np.array_equal(y[:,:9],z[:,:9])
 print(method, 'matched',p.stem)
