"""Driver and auditable inputs for the multi-energy graph example."""
import numpy as np,subprocess,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
Delta=np.array([2.,4.])
Omega=1.;eps=.6;g=.45
def edges(l):
    if l==1:return 2,[(0,1,1.)]
    return l*l,[(l*i+j,k,1.) for i in range(l) for j in range(l)
                          for k in [l*((i+1)%l)+j,l*i+(j+1)%l]]
def matrices(l,a):
    L,E=edges(l);m=len(E)
    F=np.zeros((L,m))
    for j,(v,w,t) in enumerate(E):
        F[v,j]=np.sqrt(t);F[w,j]=-np.sqrt(t)
    c=np.sqrt(a*np.array([1.,2.]))
    C=np.kron(c[None,:],F)
    B=np.block([[-F@F.T,C],[C.T,-np.kron(np.diag(Delta),np.eye(m))]])
    nu,U=np.linalg.eigh(np.diag(Delta)-np.outer(c,c))
    return B,(U.T@c)**2,nu
def setup(l,a,Beta,mu):
    L,E=edges(l);B,r,nu=matrices(l,a)
    assert a<=1 and nu.min()>-1e-12
    if a==1:nu[0]=0.
    spec=Omega-np.linalg.eigvalsh(B)
    occ=1/np.expm1(Beta*(spec-mu))
    free=np.array([sum(occ),sum(occ*(1+occ))])
    cfg=[[L,len(E),len(r)],[Beta,eps,g,Omega,mu],*E,*zip(r,nu)]
    return L,free,'\n'.join(' '.join(map(str,row)) for row in cfg)+'\n'
def jobs():
    for l in [1,3,6,10,16]:
        for a in [.6,1.]:
            yield l,a,(12 if l==1 else 6),(.35 if l==1 else .45)
def do(job):
    i,l,a,Beta,mu,rep=job
    warm,nb,ns=(10000,32,6000) if l==1 else (25000,24,3000)
    L,f,cfg=setup(l,a,Beta,mu)
    file=Path(f'raw/{l}_{a}_{rep}.dat')
    if file.exists():return
    cmd=list(map(str,['./graph',71251+100*i+rep,warm,nb,ns,rep%2]))
    data=subprocess.run(cmd,input=cfg,capture_output=True,text=True,check=True).stdout
    file.write_text(data)
if __name__=='__main__':
    Path('raw').mkdir(exist_ok=True)
    with ThreadPoolExecutor(5) as e:
        list(e.map(do,[(i,*job,rep) for i,job in enumerate(jobs()) for rep in range(8)]))
