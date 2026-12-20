from pathlib import Path
import numpy as np
from scipy.special import comb
import csv
def jack(a,F):
    m=a.mean((0,1)); val=F(m)
    def err(h):
        samples=a.reshape(h,-1,a.shape[-1]).mean(1)
        return np.std([F((h*m-x)/(h-1)) for x in samples],axis=0)*np.sqrt(h-1)
    return np.stack([val,np.maximum(err(len(a)),err(2*len(a)))],axis=1).ravel()
out=open('summary.csv','w')
c=csv.writer(out)
c.writerow('label L beta Delta mu N rho se D seD ratio seRatio W seW s ses'.split())
for path in sorted(Path('data').glob('*_0.dat')):
    label,L,B,e,g,D,mu,_=path.stem.split('_')
    L=int(L);B=int(B);D=float(D);mu=float(mu)
    a=np.array([np.loadtxt(p) for p in sorted(path.parent.glob(path.stem[:-1]+'*.dat'))])
    N=0
    if label=='metric':
        k=2*np.pi*np.arange(L)/L
        t=np.exp(-B*(1-mu+D+2-2*np.cos(k)));n=t/(1-t)
        bg=1/np.expm1(B*(1-mu))+n.mean()
        D0=(2*n*np.cos(k)-4*B*n*(n+1)*np.sin(k)**2).mean()
        def F(x):
            rho=x[0]/L+bg
            stiff=x[6]*L/B+D0
            return np.array([rho,stiff,stiff/np.sqrt(rho),x[5],x[2]/L])
    else:
        N={.96:127,.98:507}[mu]
        j=N-a[:,:,0];w=a[:,:,1];p=comb(j+L-1,L-1)*np.exp(-B*(1-mu)*j)*(j>=0)
        a=np.stack([p,p*w,p*w*w],axis=-1)
        def F(x):
            stiff=L*x[2]/(x[0]*B)
            return np.array([N/L,stiff,stiff/np.sqrt(N/L),x[1]/x[0],np.nan])
    row=[label,L,B,D,mu,N,*jack(a,F)]
    c.writerow(row); print(*row[:6],*['%.6g'%z for z in row[6:]])
