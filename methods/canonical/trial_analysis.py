"""Run inside canonical with raw data, including the earlier repeat and clock."""
from trial_run import J,command,policies
from launch import cases
from pathlib import Path
import numpy as np, csv
from audit import ED
draws=20000
def save(name,rows):
 with open(name+'.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
def stats(a,rng,ks):
 M,B,D=a.shape
 u=a.mean(1)
 ix=rng.integers(0,M,(draws,M))
 point=u.var(0,ddof=1)/M
 boot=u[ix].var(1,ddof=1)/M
 for k in ks:
  v=a.reshape(M,B//k,k,D).mean(2).var(1,ddof=1)*k/(M*B)
  point=np.maximum(point,v.mean(0))
  boot=np.maximum(boot,v[ix].mean(1))
 split=a.reshape(2*M,B//2,D)
 rh=np.sqrt(1-2/B+split.mean(1).var(0,ddof=1)/split.var(1,ddof=1).mean(0))
 hs=(a[:,B//2:].mean((0,1))-a[:,:B//2].mean((0,1)))/(2*np.sqrt(point))
 return a.mean((0,1)),point,boot,v.mean(0),v[ix].mean(1),rh,hs
def rat(a,b):
 return np.r_[a[0]/b[0],np.quantile(a[1]/b[1],[.025,.975])]
def cycle_check(ks=(1,4,8),name='cycle_primary'):
 rows=[]
 for extra in (False,True):
  rng=np.random.default_rng(12526+int(extra))
  for j in (6,8,10):
   ref=None
   for m in ('cycle','local'):
    fs=sorted(Path('repeat').glob(f'{j}_{m}_*.dat'))
    if extra and m=='cycle':fs+=sorted(Path('denom').glob(f'{j}_{m}_*.dat'))
    M=len(fs)
    a=np.stack([np.loadtxt(f)[:,[1,3]] for f in fs])
    assert a.shape==(32 if extra and m=='cycle' else 16,120,2)
    t=np.median([np.loadtxt(f)[:,9].mean()*1e6/24576 for f in Path('clock').glob(f'{m}_{j}_*.txt')])
    avg,v,bs,_,_,rh,hs=stats(a,rng,ks)
    costs=[(v[i]*M*t,bs[:,i]*M*t) for i in range(2)]
    if m=='cycle':ref=avg,v,costs,rh,hs
    else:
     for i,key in enumerate(['m','e']):
      r,l,h=rat(costs[i],ref[2][i])
      rows.append(dict(case=j,cycles=32 if extra else 16,obs=key,mean=ref[0][i],se=np.sqrt(ref[1][i]),split=ref[3][i],half=ref[4][i],local=avg[i],local_se=np.sqrt(v[i]),pull=(avg[i]-ref[0][i])/np.sqrt(v[i]+ref[1][i]),R=r,low=l,high=h))
      print('cycle',j,rows[-1]['cycles'],key,'%.8f +/- %.8f   R %.4f [%.4f,%.4f]   z %.2f'%(ref[0][i],ref[1][i]**.5,r,l,h,rows[-1]['pull']))
 save(name,rows)
def clocks():
 rows=[]; T={};checks=0
 for j in J:
  for p in policies:
   t=[]
   for r in range(5):
    fn=lambda m:Path(f'serial_new/{j}_{p}_{r}_{m}.dat')
    ms=(0,1,2) if p else (0,1,2,16)
    x={m:np.loadtxt(fn(m)) for m in ms}
    for m,cols in [(0,[1,2,3,4,7,8]),(1,[1,2,5,6,7,8])]:
     assert np.array_equal(x[m][:,cols],x[2][:,cols])
     assert fn(m).with_suffix('.log').read_text().splitlines()[-1]==fn(2).with_suffix('.log').read_text().splitlines()[-1]
    checks+=1
    t.append([x[m][:,10].mean()*1e6/8192 for m in ms])
   for m,times in zip(ms,np.array(t).T):
    rows.append(dict(case=j,policy=p,meas=m,median=np.median(times),low=min(times),high=max(times)))
    T[j,p,m]=np.median(times)
 save('trial_times',rows)
 print(checks,'identical calibration triplets')
 return T
def controlled():
 T=clocks()
 rng=np.random.default_rng(419120)
 out=[];cost=[];aud=0;err=0;nc=0;count=0
 with open('production.csv') as f:controls={int(r['case']):r for r in csv.DictReader(f) if r['program']=='cycle'}
 for j in J:
  if j<3: ref,referr=np.array(ED(*cases[j],verbose=False)[:2]),np.zeros(2)
  else:
   ctrl=controls[j]
   ref,referr=[np.array([float(ctrl[k+s]) for s in ('m','rho')]) for k in ('','se_')]
  data={}
  for p in policies:
   M=16 if j in (6,8) else 12
   paths=[Path(f'factorial/{j}_{p}_{r}.dat') for r in range(M)]
   x=np.stack([np.loadtxt(f) for f in paths])
   assert x.shape==(M,80,11)
   for f in paths:
    line=f.with_suffix('.log').read_text().splitlines()[-1].split()
    aud+=int(line[1]);err=max(err,float(line[3]))
   n=M*80*command(j,p,0)[6]
   count+=n;nc+=M
   a=x[:,:,[1,3,5,3]].copy();a[:,:,3]-=a[:,:,2]
   avg,v,bs,v8,b8,rh,hs=stats(a,rng,[1,4,8])
   for i,key in enumerate(['m','d','a','d-a']):
    idx=int(i>0)
    z=(avg[i]-(ref[idx] if i<3 else 0))/np.sqrt(v[i]+(referr[idx]**2 if i<3 else 0))
    sd=(x[:,:,2+2*i].mean()-avg[i]**2)**.5 if i<3 else np.nan
    out.append(dict(case=j,L=cases[j][0],beta=cases[j][-1],policy=p,obs=key,mean=avg[i],se=v[i]**.5,se8=v8[i]**.5,sd=sd,residual_inflation=((a[:,:,3].var(axis=1,ddof=1).mean()*n/(M*80*64))/(x[:,:,4].mean()+x[:,:,6].mean()-2*x[:,:,9].mean())) if i==3 else np.nan,rhat=rh[i],half=hs[i],pull=z,attempts=n))
    if i<3:
     ti=T[j,p,int(i==2)]
     data[p,key]=[(v[i]*n*ti,bs[:,i]*n*ti),(v8[i]*n*ti,b8[:,i]*n*ti),ti,sd]
  for label,a,b in [('A','0d','0a'),('U','0d','1d'),('UA','0d','1a'),('R','0d','2d'),('RA','0d','2a'),('A|U','1d','1a'),('U|A','0a','1a'),('A|R','2d','2a'),('R|A','0a','2a'),('mU','0m','1m'),('mR','0m','2m')]:
   src,dst=[data[int(k[0]),k[1]] for k in (a,b)]
   g,lo,hi=rat(src[0],dst[0]);g8,l8,h8=rat(src[1],dst[1])
   cost.append(dict(case=j,contrast=label,gain=g,low=lo,high=hi,g8=g8,low8=l8,high8=h8,clock=dst[2]/src[2],instvar=(dst[3]/src[3])**2,varmean=dst[0][0]/src[0][0]*src[2]/dst[2]))
  print(j,' '.join('%s %.2f (%.2f,%.2f)'%(d['contrast'],d['gain'],d['low'],d['high']) for d in cost[-11:]))
 save('trial_summary',out);save('trial_gains',cost)
 print(nc,count,aud,err)
 for name in ['rhat','half','pull']:
  for k in [0,1,2]:
   sub=[d for d in out if (2 if d['obs']=='d-a' else int(d['case']>=3))==k]
   e=max(sub,key=lambda d:abs(d[name]))
   print(name,k,e['case'],e['policy'],e['obs'],e[name])
if __name__=='__main__':
 print('Primary SE rule for cycles')
 cycle_check()
 print('Sensitivity with 20-block groups added')
 cycle_check((1,4,8,20),'cycle_extended')
 controlled()
