"""Primary, sensitivity and paired diagnostics for the 32-site repeat."""
from trial_analysis import *
tim={(int(r['policy']),int(r['meas'])):float(r['median']) for r in csv.DictReader(open('trial_times.csv')) if int(r['case'])==5}
rows=[]; contrasts=[]
for old in [True,False]:
 study='original' if old else 'repeat'
 rng=np.random.default_rng(327400+int(old))
 costs={}
 for p in (0,1):
  M=12 if old else 32
  files=[Path(f'factorial/5_{p}_{r}.dat' if old else f'check32/{p}_{r}.dat') for r in range(M)]
  x=np.stack([np.loadtxt(f) for f in files])
  assert x.shape==(M,80 if old else 170,11)
  if not old:x=x[:,10:]
  assert all(float(f.with_suffix('.log').read_text().splitlines()[-1].split()[3])<1.e-8 for f in files)
  N=x.shape[1]
  a=x[:,:,[1,3,5,3]].copy()
  a[:,:,3]-=a[:,:,2]
  mu,v,boot,bv,bboot,rh,hs=stats(a,rng,[1,4,8])
  ch=a.mean(1).std(0,ddof=1)/M**.5
  err=[a.reshape(M,N//k,k,4).mean(2).var(1,ddof=1).mean(0)**.5/(M*N/k)**.5 for k in [1,4,8]]
  for i,obs in enumerate(['m','d','a','d-a']):
   rows.append(dict(study=study,policy=p,obs=obs,mean=mu[i],se=v[i]**.5,between=ch[i],b1=err[0][i],b4=err[1][i],b8=err[2][i],split=rh[i],half=hs[i]))
   if i<3:
    t=tim[p,int(i==2)]*M*N*32768
    costs[p,obs]=[(v[i]*t,boot[:,i]*t),(bv[i]*t,bboot[:,i]*t)]
   if obs=='a':print(study,p,rows[-1])
 for label,s,d in [('U','0d','1d'),('A','0d','0a'),('UA','0d','1a'),('U|A','0a','1a'),('A|U','1d','1a'),('mU','0m','1m')]:
  g,h=[rat(costs[int(s[0]),s[1]][k],costs[int(d[0]),d[1]][k]) for k in (0,1)]
  contrasts.append(dict(study=study,comparison=label,g=g[0],low=g[1],high=g[2],g8=h[0],low8=h[1],high8=h[2]))
  print(study,label,g,h)
save('check32_means',rows)
save('check32_gains',contrasts)
