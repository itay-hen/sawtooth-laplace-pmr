from stats import *
from audit import matrices
import math
def diagnose():
 ed=np.loadtxt('audit.txt',skiprows=1,max_rows=7)
 labels=['size00','size01','size02','size03','test6','test7','test8']
 for label,row in zip(labels,ed):
  x=read(label); assert (x[0,0,:3]==row[:3]).all()
  m,e=stats(x[:,:,[8,9,11]])
  print(label,'standardized residuals',(m-row[5:8])/e)
 for a,b in [('size12','test5'),('size17','test3')]:
  u,e=stats(read(a)[:,:,8:11]);v,f=stats(read(b)[:,:,8:11])
  print(a,b,'independent batch difference (SE)',(u-v)/np.hypot(e,f))
 for a in ['test1','test3','test5','size12','size17']:
  y=read(a)[:,:,8:11]
  print(a,'lag 1 correlations per chain')
  for z in y:
   print(' '.join('%.3f'%np.corrcoef(w[1:],w[:-1])[0,1] for w in z.T))
if __name__=='__main__':diagnose()
