from recheck import *
for v in [1,2]:
 def E(t):return sum(ed(v,N,t) for N in range(7))
 a=E(0);u=a/a[0]
 def D(t):return .5*np.log(a[0]/E(t)[0])/t**2
 d=(4*D(.02)-D(.04))/3
 k,c=next((k,c) for k,c in groups('l4').items() if k[5]==v)
 p=run(k,c)
 print("alpha",v,"chains",len(c),"N<=6",flush=True)
 for name,target in zip(['n','kap','atom','C1','D'],[u[1]/4,4*(u[2]-u[1]**2),u[3],u[4],d]):print(name,target,p[name],p[name+'_se'],(p[name]-target)/p[name+'_se'],flush=True)
