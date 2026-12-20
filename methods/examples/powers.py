"""Direct Monte Carlo in Laplace space with no inversion. Pure NumPy."""
import numpy as np
n=7;h=1.;lam=.14;g=lam/n;s=8.
z=np.arange(1<<n);T=np.zeros((len(z),)*2);D=np.zeros(len(z))
for i in range(n):
 T[z,z^(1<<i)]=1
 D+=.09*(-1)**i*(1-2*(z>>i&1))*(1-2*(z>>((i+1)%n)&1))+.03*(1-2*(z>>i&1))
H=np.diag(D)-h*T+g*T@T
e=np.linalg.eigvalsh(H)
a=s+D.max()
rho1=(h*n+np.sqrt((h*n)**2-4*g*n*n*a))/(2*a)
rho2=h*n/a-rho1
U=D.max()-D;scale=a-n*h+lam*n
r=U.max()/scale
assert 0<rho2<rho1<1 and r<1
rng=np.random.default_rng(77211)
for p in [1,2,4]:
 # Each copy of R contributes geom(1-r)-1 diagonal insertions,
 # with one more kinetic segment than diagonal insertions.
 reps=600000
 initial=rng.integers(len(z),size=reps);state=initial.copy()
 weight=np.ones(reps)
 for j in range(p):
  remain=rng.geometric(1-r,size=reps)
  live=np.arange(reps)
  while len(live):
   moves=rng.geometric(1-rho1,len(live))+rng.geometric(1-rho2,len(live))-2
   for i in range(moves.max()):
    ids=live[moves>i]
    state[ids]^=1<<rng.integers(n,size=len(ids))
   remain[live]-=1
   live=live[remain[live]>0]
   weight[live]*=U[state[live]]/U.max()
 y=(state==initial)*weight*(1/(scale*(1-r)))**p
 val,err=y.mean(),y.std(ddof=1)/np.sqrt(reps)
 exact=((s+e)**(-p)).mean()
 print('p',p,'draws',reps,'normalized trace',val,'stderr',err,'exact',exact,'z-score',(val-exact)/err)
 assert abs(val-exact)<5*err
