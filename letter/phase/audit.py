import numpy as np,pandas as pd,glob
from quick import load
f=pd.read_csv("results.csv")
count=0; total=0; ident=0;bl=0
for path in sorted(glob.glob('data/*.dat')):
 (l,L,B,e,g,v,m,r),a=load(path)
 assert np.isfinite(a).all()
 ident=max(ident,max(abs(a[:,0]-a[:,2]-a[:,3])))
 A=12+2*(1+L//2)
 if a.shape[1]>A+1:
    z=4*L+1
    assert np.allclose(a[:,A:A+z].sum(1),1)
    assert np.allclose(a[:,A+z:A+2*z].sum(1),a[:,6])
    assert np.allclose(a[:,A+2*z:A+3*z].sum(1),a[:,2])
 bl+=len(a)
 count+=1
assert len(f)>0 and f.r.sum()==count
print('Chains, bins, settings by label, number residual',count,bl,len(f),ident)
print(f.groupby('lab').r.sum())
# Exclude no-event/low-event cases. Comparisons are diagnostic, without multiplicity corrections.
for sel in ['lab in ["sat","deep","off"] and mu>=.9','lab in ["comm","mode","fluid"] and mu!=.62','lab=="hole" and B>=512','lab=="part" and B>=512','lab=="bkt"']:
 d=f.query(sel)
 print(sel,len(d))
 for k in (['lo'] if 'hole' in sel else (['hi'] if 'part' in sel else ['n','D','atom','W'])):
    x=d[k+'_drift']/(2*d[k+'_se'])
    if k=='W':x=d[k]/d[k+'_se']
    print(k,'median |z|, max |z|, count exceeding 3', abs(x).median().round(2),abs(x).max().round(2),sum(abs(x)>3))
print('Worst high-density drifts')
d=f.query('lab in ["sat","deep","off","mode"] and mu>=.9').copy()
for y in ['n','D','atom']:
 d[y+'z']=d[y+'_drift']/(2*d[y+'_se'])
 print(d.loc[abs(d[y+'z']).nlargest(2).index,['lab','L','B','v','mu',y,y+'_se',y+'z']].to_string(index=False))
print('Thermal comparisons at fixed L')
print(f.query('lab in ["sat","mode","deep"] and mu==.98')[['lab','L','B','n','n_se','Ds','Ds_se','atom','Frac','Frac_se']].to_string(index=False))
