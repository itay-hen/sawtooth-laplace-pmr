import pandas as pd,numpy as np
x=pd.read_csv("inputs.csv")
g=.45
a=x.v;d=1-x.mu
x['n_e_leading']=.5+.4/(4*g*np.sqrt(x.n))
x['n_e_coherent']=.5+(.4-d)*d/(2*g*g)
x['D_leading']=(2-a)*x.n+g*a/4*np.sqrt(x.n)
x['D_coherent']=2*(1-a/(2+d))*(g*g/(4*d*d)-(.4-d)**2/(4*g*g))
for approach in ['leading','coherent']:
 x['D_diff_over_SE_'+approach]=(x['D_'+approach]-x.D)/x.D_se
 x['ne_diff_over_SE_'+approach]=(x['n_e_'+approach]-x.atom)/x.atom_se
x['scaled_ne']=np.sqrt(x.n)*(x.atom-.5)
x.to_csv('comparison.csv',index=False)
print(x.query('lab=="deep" or (L==16 and mu==.96)')[['L','v','mu','D','D_se','D_leading','D_coherent','D_diff_over_SE_coherent','scaled_ne']].to_string(index=False))
