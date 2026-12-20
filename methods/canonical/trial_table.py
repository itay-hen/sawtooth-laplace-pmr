"""Generate the LaTeX rows for the controlled comparison."""
import csv
from launch import cases
data={(int(x['case']),x['contrast']):x for x in csv.DictReader(open('trial_gains.csv'))}
def num(a):
 a=float(a)
 return f'{a:.0f}' if a>=10 else f'{a:.1f}' if a>=2 else f'{a:.2f}'
def ci(j,k):
 r=data[j,k]
 return '%s [%s, %s]'%tuple(num(r[t]) for t in ('gain','low','high'))
for j in [2,4,5,6,8,7]:
 l,n,b=cases[j]
 print(f'{l}&{b}&'+'&'.join(ci(j,k) for k in ['U','A','UA','U|A','A|U'])+r'\\')
