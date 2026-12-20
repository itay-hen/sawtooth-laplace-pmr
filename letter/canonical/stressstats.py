from stats import *
for i in range(9):
 x=read('test'+str(i));y=x[:,:,8:13];m,e=stats(y)
 print(i,*x[0,0,:3],*['%.8g %.3g'%p for p in zip(m,e)])
 for j in range(4):
  z=y[j];a=z.mean(0);err=z.std(0,ddof=1)/10
  print(j,' '.join('%.5g(%.2g)'%(a[t],err[t]) for t in (0,1,2)),round(a[4],3))
