import numpy as np,subprocess
from launch import cases
from audit import ED
from scipy.integrate import quad_vec
from pathlib import Path
from metrics import stats
def independent(L,N,B):
    # Real-space generator, spectral theorem in the original Hermitian basis
    I=np.eye(L);D=I-np.roll(I,1,axis=0)
    h=np.block([[D@D.T,-2**.5*D],[-2**.5*D.T,2*I]])
    e,M=np.linalg.eigh(h)
    def f(r):
        t=r*B
        return np.outer((1,r),np.exp(-np.arange(1,N+1)[:,None]*B*e+t*e)@(M[0]**2))*(.45*B)**2*np.exp(.4*t)
    y=quad_vec(f,0.,1.,epsabs=1e-12)[0]
    p=np.r_[1.,y[0]]; p[1]+=np.exp(.4*B)
    dp=np.r_[0.,y[1]]; dp[1]+=np.exp(.4*B)
    def cv(x,y):return np.convolve(x,y)[:N+1]
    a=np.r_[1.,np.zeros(N)]
    for v in e:a=cv(a,np.exp(-np.arange(N+1)*B*v))
    for j in range(L-1):a=cv(a,p)
    z=cv(a,p)[-1]
    return [p[1],y[0,0],dp[1],L*cv(a,np.r_[0.,y[0]])[-1]/z,cv(a,dp)[-1]/z]
worst=0
for j,(L,N,B) in enumerate(cases):
    actual=np.array(Path(f'prod/local_{j}_0.log').read_text().splitlines()[1].split()[1:4]+Path(f'prod/local_{j}_0.log').read_text().splitlines()[1].split()[5:7],float)
    err=np.max(abs(independent(L,N,B)-actual))
    worst=max(err,worst)
    print('quadrature',j,err)
    assert err<1e-8
    if j in (0,1,2):
        ref=np.array(ED(L,N,B,verbose=False)[:2])
        print('exact',ref)
        for m in ['hen','heat','cycle','bridge','local']:
            s=stats(m,j)
            print(m, (s['mu']-ref)/s['err'])
print('max error',worst)
for m in ['hen','heat']:
 logs=[f.read_text().splitlines()[1].split() for f in Path('prod').glob(m+'_*.log')]
 print(m,len(logs),sum(int(v[1]) for v in logs),max(float(v[3]) for v in logs))
