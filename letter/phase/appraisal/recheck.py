from concurrent.futures import ThreadPoolExecutor
import subprocess
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from itertools import combinations_with_replacement
from analysis import groups,run
def mc(vr):
 v,r=vr
 with open(f'data/l4_4_16_0.6_0.45_{v}_0.34_{r}.dat','w') as f:subprocess.run(['./w','4','16','.6','.45',str(v),'.34',str(981232+r+20*v),'8000','24','5000',str(r%2)],stdout=f,check=True)
def ed(v,N,t):
 S=[s for s in combinations_with_replacement(range(12),N) if all(i<8 or i!=j for i,j in zip(s,s[1:]))]
 idx={s:i for i,s in enumerate(S)}
 r=[];c=[];data=[];diag=[];A=[];M=[];C=[];P=[]
 for j,s in enumerate(S):
    b=sum(x>=8 for x in s);A.append(b);diag.append(3*N-2.4*b)
    for i in range(4):
        h=(i+1)%4
        for x,y,w in [(i,h,-np.exp(1j*t/4)),(4+i,i,-np.sqrt(v)),(4+i,h,np.sqrt(v)*np.exp(1j*t/4)),(8+i,i,-.45),(8+i,8+h,0)]:
            if not x in s or y>=8 and y in s:continue
            l=list(s);l.remove(x);l.append(y)
            k=idx[tuple(sorted(l))]
            if w==0:M.append(j);C.append(k);continue
            r.append(k);c.append(j);data.append(w*np.sqrt(s.count(x)*l.count(y)))
 d=len(S);H=coo_matrix((data,(r,c)),shape=(d,d)).tocsr();H=H+H.getH();H.setdiag(diag)
 if t==0:H=H.real
 if d<180:e,U=np.linalg.eigh(H.toarray())
 else:
    e,U=eigsh(H,k=30,which='SA',tol=1e-11,v0=np.random.default_rng(413).normal(size=d))
 a=np.exp(-16*(e-N*.34))
 z=a.sum()
 if d>=180: print('tail',N, t,d*a.min(),flush=True)
 return np.array([z,N*z,N*N*z,np.array(A)@(abs(U)**2@a)/4,((U[C].conj()*U[M]).sum(0).real@a)/4])
if __name__=='__main__':
 with ThreadPoolExecutor(6) as f:list(f.map(mc,[(v,r) for v in [1,2] for r in range(8)]))
 for k,c in sorted(groups('l4').items()):
    p=run(k,c);v=k[5]
    def E(t):return sum(ed(v,N,t) for N in range(6))
    a=E(0);u=a/a[0]
    def D(t):return .5*np.log(a[0]/E(t)[0])/t**2
    d=(4*D(.02)-D(.04))/3
    print('v',v,a[0])
    for name,target in zip(['n','kap','atom','C1','D'],[u[1]/4,4*(u[2]-u[1]**2),u[3],u[4],d]):print(name,target,p[name],p[name+'_se'],(p[name]-target)/p[name+'_se'])
