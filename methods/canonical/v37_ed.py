"""One-excitation directed ring. Compare the spin density with dense ED."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import os
import subprocess
import sys
import tempfile
lib=Path(sys.argv[1]).resolve()
source=Path(__file__).resolve().with_name('pmr.cpp')
L=3
alpha,g,eps,beta=1.4,.8,.4,1.1
h=np.diag([2+alpha]*L+[2-alpha]*L+[eps-1]*L)
for i in range(L):
    j=(i+1)%L
    for a,b,c in [(i,j,1),(j,i,1),(i,2*L+i,g),(2*L+i,i,g),
                  (2*L+i,L+i,g),(L+i,i,alpha),(i,L+i,2-alpha)]:
        h[b,a]-=c
e,v=np.linalg.eig(h)
rho=(v*np.exp(-beta*e))@np.linalg.inv(v)
target=(np.trace(rho[2*L:,2*L:])/np.trace(rho)/L).real
with tempfile.TemporaryDirectory() as d:
    exe=Path(d)/'probe'
    for flags in [[],['-DHEN_UPMR']]:
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O2','-DPMR_V37','-I',lib,
                        *flags,source,lib/'closed_proposal.cpp','-o',exe],check=True)
        def run(seed):
            cmd=[exe,*map(str,[L,1,beta,eps,g,seed,40,6400,alpha])]
            r=subprocess.run(cmd,check=True,capture_output=True,text=True)
            assert int(r.stderr.split('v37 ')[1].split('/')[0])>0
            return np.fromstring(r.stdout,sep=' ').reshape(40,-1)[:,[3,5]].mean(0)
        with ThreadPoolExecutor(4) as pool:
            a=np.array(list(pool.map(run,range(400,424))))
        se=a.std(0,ddof=1)/np.sqrt(len(a))
        print(flags,'thermal and seam density',a.mean(0),'ED',target,'SE',se,flush=True)
        assert np.all(se>0) and np.all(abs(a.mean(0)-target)<6*se)
