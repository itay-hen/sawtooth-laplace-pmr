import pandas as pd,sys
D=pd.read_csv('results.csv')
a=D.query(sys.argv[1]).sort_values(['lab','L','B','v','mu'])
for _,r in a.iterrows():
 print(r.lab,r.L,int(r.B),r.v,r.mu,*['%.6g(%.2g)'%(r[c],r[c+'_se']) for c in sys.argv[2:]])
