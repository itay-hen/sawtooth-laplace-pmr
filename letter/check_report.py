"""Recompute the reported reblocking diagnostic and compare selected SI numbers."""
from pathlib import Path
import numpy as np, pandas as pd
from canonical.coldstats import cold
import os
os.chdir('canonical')
mu,err,d,chains=cold(1)
print('beta 10 emitter density, errors (chain, 1, 5, 10), acceptance range')
print(mu[1],d[:,1],chains[:,3].min(),chains[:,3].max())
np.testing.assert_allclose(1e4*d[:,1],[2.49,1.55,1.84,2.02],atol=.0051)
os.chdir('..')
M=pd.read_csv('metric/summary.csv')
z=M[(M.label=='metric')&(M.mu==.98)].sort_values('Delta')
np.testing.assert_allclose(z.ratio,[.442547,.218900,.109844,.055172],atol=1.e-6)
print('Delta, D/sqrt(rho), SE, relative difference from asymptote')
for x in z.itertuples():print(x.Delta,x.ratio,x.seRatio,x.ratio*x.Delta/.45-1)
assert len(pd.read_csv('phase/results.csv'))==330
q=np.loadtxt('metric/asymmetric.txt',skiprows=1)
np.testing.assert_allclose(q[:,-1],[1.15119,1.07320,1.04291,1.02811,1.01981],atol=5.1e-6,rtol=0)
print('Letter numerical checks passed')
