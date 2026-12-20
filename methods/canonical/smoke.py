from pathlib import Path
import numpy as np, subprocess
for L,N,B,alpha in [(3,1,1,2),(4,2,2,1),(6,3,4,2),(8,8,2,2),(16,16,2,2),(5,3,2.5,1.4)]:
    for prog in ['pmr','hen','opitz']:
        r=subprocess.run([f'./{prog}',*map(str,[L,N,B,.6,.45,71,4,1600,alpha])],text=True,capture_output=True,check=True)
        x=np.loadtxt(r.stdout.splitlines())[:,:9]
        assert np.isfinite(x).all() and x.shape==(4,9)
        if prog=='pmr': ref=x
        assert np.max(abs(x-ref))<1.e-8,(L,prog)
    print('matched',L,N,B,alpha)
