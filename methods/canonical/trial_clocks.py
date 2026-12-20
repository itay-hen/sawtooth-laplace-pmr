"""Sensitivity to first timing pass, which partly overlapped other checks."""
from trial_analysis import save,J
from pathlib import Path
import csv,numpy as np
def get_times(folder):
 times={}
 for j in J:
  for p in range(3):
   for m in (0,1,2,16) if not p else (0,1,2):
    t=[np.loadtxt(Path(folder,f'{j}_{p}_{r}_{m}.dat'))[:,10].mean()*1e6/8192 for r in range(5)]
    times[j,p,m]=np.median(t)
 return times
new=get_times('serial_new')
first=get_times('serial_first')
data=[]
arms={'U':(0,0,1,0),'A':(0,0,0,1),'UA':(0,0,1,1),'U|A':(0,1,1,1),'A|U':(1,0,1,1),'RA':(0,0,2,1),'R':(0,0,2,0),'A|R':(2,0,2,1),'R|A':(0,1,2,1),'mU':(0,0,1,0),'mR':(0,0,2,0)}
for row in csv.DictReader(open('trial_gains.csv')):
 j=int(row['case']);k=row['contrast'];i,a,u,b=arms[k]
 g=float(row['gain'])
 factor=first[j,i,a]/first[j,u,b]*new[j,u,b]/new[j,i,a]
 data.append(dict(case=j,contrast=k,gain=g,first=g*factor,factor=factor))
save('clock_sensitivity',data)
