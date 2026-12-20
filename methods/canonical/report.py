from stats import *
import csv
methods=['pmr','hen','trace','factor','cycle']
if __name__=='__main__':
 allrows=[]
 for a,l,n,b,p,c in cases:
  print(a,l,n,b)
  if len(list(Path('data').glob(a+'*.txt')))!=30:continue
  base=results(a,'cycle')
  for method in methods:
   v=results(a,method)
   print(method,' '.join('%.6g(%.2g)'%p for p in zip(v['mu'][:2],v['se'][:2])), 'sec %.3g us %.3g acc %.3f'%(v['time'],v['rate'],v['acc']),v['rh'][:2].round(3),'ratio', (v['v'][:2]/base['v'][:2]).round(1))
   row=dict(case=a,L=l,N=n,beta=b,method=method,seconds=v['time'],attempts=v['n'],accept=v['acc'],mean_order_or_cycles=v['q'])
   for j,key in enumerate(['pairs','density','P0']):
    row.update({key:v['mu'][j],key+'_SE':v['se'][j],key+'_Rhat':v['rh'][j],key+'_time_ratio':v['v'][j]/base['v'][j] if base['v'][j] and v['v'][j] else None})
   allrows.append(row)
 with open('comparison.csv','w') as f:
  w=csv.DictWriter(f,lineterminator='\n',fieldnames=allrows[0].keys());w.writeheader();w.writerows(allrows)
