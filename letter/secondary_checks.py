"""Secondary checks for the stiffness Letter. Run from the Letter directory."""
import pandas as pd,numpy as np
from metric.asymmetric import moments
D=pd.read_csv('metric/summary.csv')
for d,v in D[D.label=='metric'].groupby('Delta'):
 x=v.rho.to_numpy()**(-.5)
 y=.45/d-v.ratio.to_numpy()
 w=1/v.seRatio.to_numpy()**2
 c=(w*x*y).sum()/(w*x*x).sum()
 err=(w*x*x).sum()**-.5
 loss=sum(w*(y-x*c)**2)
 print('Delta, c, SE, weighted residual sum, deficit fraction, standardized offset', d,c,err,loss,y[-1]/(.45/d),y[-1]*w[-1]**.5)
 if d==2:
  np.testing.assert_allclose([c,err,loss],[.05168,.004495,.74963],atol=.00001)
z=pd.read_csv('phase/results.csv').query('e==0.6 and g==0.45 and v==2 and B==192 and mu==.98').sort_values('L')
assert z.L.tolist()==[8,16,24]
print(z[['L','B','mu','n','Ds','Ds_se']].to_string(index=False))
np.testing.assert_allclose(z.Ds,[.223885,.220977,.223758],atol=1e-6)
w=1/z.Ds_se**2
avg=(z.Ds*w).sum()/w.sum()
print('Common value diagnostic',avg, 'weighted residual sum',sum((z.Ds-avg)**2*w))
for h,u in [(8,4),(27,9)]:
 probability,mean,value=moments(h,u,reflection=True)
 print('Reflection invariant',h,u,probability,mean,value)
 assert abs(mean)<1.e-10 and value>1
 np.testing.assert_allclose(value,1.52684 if h==8 else 1.28106,atol=.000006)
