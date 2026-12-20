from pathlib import Path
import subprocess
import numpy as np
for m in ['hen','heat','local','cycle','bridge']:
 for letter in ['2','6'] if m in ['heat','local'] else ['2']:
  f=Path('prod')/f'{m}_{letter}_0.dat'
  command=f.with_suffix('.log').read_text().splitlines()[0].split()
  res=subprocess.run(command,capture_output=True,text=True,check=True)
  x=np.loadtxt(res.stdout.splitlines());y=np.loadtxt(f)
  assert x.shape==y.shape==(80,10)
  err=abs(x[:,:9]-y[:,:9]).max()
  assert err<1e-9,(m,letter,err)
  print(f,err)
