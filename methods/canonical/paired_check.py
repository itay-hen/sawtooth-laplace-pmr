"""Paired UPMR and direct PMR checks. Read production bins before serial clocks."""
import numpy as np
import csv,json
from pathlib import Path
from stats import results
from run import cases
from audit import ED
blocks=steps=checks=0
err=delta=0.
for a,L,N,B,p,c in cases+[('j',4,2,2,60000,0)]:
    paths=sorted(Path('data').glob(a+'_hen_*.txt'))
    assert len(paths)==6
    for q in paths:
        x=np.loadtxt(q);y=np.loadtxt(str(q).replace('_hen_','_pmr_'))
        assert x.shape==y.shape==(60 if a=='j' else 80,10)
        d=np.max(abs(x[:,:9]-y[:,:9]))
        assert d<1e-8,(q,d)
        delta=max(delta,d); blocks+=len(x);steps+=len(x)*p
        r=q.with_suffix('.log').read_text().split()
        assert r[0]=='checks' and int(r[1])>0
        checks+=int(r[1]); err=max(err,float(r[3]))
    if a in 'abcdj':
        theory=np.array(ED(L,N,B,v=(1 if a=='j' else 2**.5),verbose=False)[:3])
        d=results(a,'hen')
        print(a,'density',d['mu'][1],'+-',d['se'][1],'pulls, m density P0', (d['mu']-theory)/d['se'])
print('blocks',blocks,'retained attempts',steps,'largest block discrepancy',delta,'audits',checks,'maximum diagnostic',err)
assert blocks==4680
if len(list(Path('paired').glob('*.txt')))<162:
    print("Timing data missing. Only production was checked.")
    exit()
rows=[]
for a,L,N,B,p,c in cases:
    programs=['pmr','hen','opitz','trace','factor','cycle']
    times=np.empty((len(programs),3))
    for k in range(3):
        for i,name in enumerate(programs):
            f=Path(f'paired/{a}_{name}_{k}.txt')
            z=np.loadtxt(f,skiprows=1)[:,:9]
            if i==0:ref=z
            if i in (1,2):assert abs(z-ref).max()<1.e-8,(f,abs(z-ref).max())
            times[i,k]=float(f.read_text().splitlines()[0])*1e6
    t=np.median(times,axis=1)
    print(a, 'L',L,'beta',B, 'microseconds',t.round(4),'baseline/UPMR',round(t[0]/t[1],3),'Opitz/UPMR',round(t[2]/t[1],3))
    rows.append([a,L,N,B,*t,t[0]/t[1],t[2]/t[1],*times[0],*times[1],*times[2]])
with open('engine.csv','w') as f:
    c=csv.writer(f,lineterminator="\n");c.writerow(['case','L','N','beta',*programs,'pmr_over_hen','opitz_over_hen',*[s+str(k) for s in programs[:3] for k in range(3)]]);c.writerows(rows)
