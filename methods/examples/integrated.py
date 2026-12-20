"""Independent positive draws of the integrated one-excitation expansion."""
import numpy as np
from scipy.special import gammainc
rng=np.random.default_rng(137245)
E=np.arange(1.,4.)
C=np.sqrt(np.array([1,11,10])/22)
P=np.vstack([C,C*[-1,1,-1]])
g=.5
H=np.block([[np.diag(E),-g*P.T],[-g*P,np.zeros((2,2))]])
def draw(beta,n):
    lam=beta*np.sqrt(2)*g
    # Condition Poisson order on strictly positive even order.
    q=np.zeros(n,dtype=int)
    while True:
        mask=(q==0)|(q%2==1)
        if not mask.any():break
        q[mask]=rng.poisson(lam,mask.sum())
    values=np.empty(n)
    for r in np.unique(q//2):
        for photon in (0,1):
            # independent averaging over both seam types
            ix=np.flatnonzero(q==2*r); m=len(ix)
            shape=np.full(r+1-photon,2.)
            if photon:shape[0]=3
            else:shape[-1]=1
            y=rng.dirichlet(shape,size=m)[:,:r]*beta
            I=rng.integers(2,size=(m,r))
            w=P[I]*P[np.roll(I,-1,axis=1)]
            A=(w*(-np.expm1(-y[:,:,None]*E)/E)).sum(axis=2)/y
            if photon:
                t=y[:,0,None]
                A[:,0]=2*(w[:,0,:]*gammainc(2,t*E)/E**2).sum(1)/y[:,0]**2
            assert A.min()>=-2e-13 and A.max()<=1+2e-13
            if not photon:values[ix]=A.prod(axis=1)
            else:values[ix]+=A.prod(axis=1)
    values*=np.cosh(lam)-1
    z0=2+np.exp(-beta*E).sum()
    return z0+values.mean(),values.std(ddof=1)/np.sqrt(n)
if __name__=='__main__':
    for beta in [2,4,8]:
        z=np.exp(-beta*np.linalg.eigvalsh(H)).sum()
        q,err=draw(beta,300000)
        print('beta',beta,'ED',z,'MC',q,'SE',err,'pull',(q-z)/err)
        assert abs(q-z)<5*err
