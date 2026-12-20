"""Numerical regression of the main cost comparisons from raw chains."""
from pathlib import Path
import csv, numpy as np
def rows(f):
 with open(f+'.csv') as stream:return list(csv.DictReader(stream))
def compare(ds,col,tgt):
 np.testing.assert_allclose([float(d[col]) for d in ds],tgt,rtol=0,atol=0.0006)
s=rows('trial_summary')
assert len(s)==96 and sum(int(d['attempts']) for d in s if d['obs']=='m')==1163919360
z=[d for d in s if d['obs']=='d-a' and d['policy']!='0']
assert all(.93<float(d['residual_inflation'])<1.08 for d in z)
assert max(abs(float(d['pull'])) for d in s)<2.47
compare([d for d in rows('trial_gains') if d['contrast']=='U|A' and int(d['case']) in (5,6,7,8)],'gain',[.461,.863,2.000,1.264])
compare([d for d in rows('cycle_primary') if d['cycles']=='32'],'R',[.275,.201,.201,.274,.584,.406])
compare([d for d in rows('cycle_extended') if d['cycles']=='32'],'R',[.285,.204,.201,.249,.494,.455])
q=[d for d in rows('check32_gains') if d['comparison']=='U|A']
compare(q,'g',[.461,1.773])
compare(q,'g8',[1.008,1.050])
assert len(list(Path('check32').glob('*.dat')))==64
print('Controlled analysis, extended cycle comparison and independent 32-cell repeat passed.')
