from run import run
import concurrent.futures as cf
from stats import results
from audit import ED
import numpy as np
if __name__=='__main__':
 # alpha=1 away from the flat band
 h=ED(4,2,2,v=1)
 with cf.ThreadPoolExecutor(6) as e:
  list(e.map(run,[('j',4,2,2,60000,m,1040101+j+100*i,60,1) for i,m in enumerate(('pmr','trace','factor')) for j in range(6)]))
 for m in ('pmr','trace','factor'):
  s=results('j',m)
  print(m,s['mu'],s['se'],'z',(s['mu']-h[:3])/s['se'])
 for a,l,n,b in [('a',4,2,1),('b',4,4,2),('c',6,3,2),('d',6,3,4)]:
  h=ED(l,n,b)
  for m in ('pmr','trace','factor','cycle'):
   s=results(a,m);print(m,'z',(s['mu']-h[:3])/s['se'])
