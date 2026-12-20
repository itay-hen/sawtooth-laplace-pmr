import numpy as np
from itertools import combinations_with_replacement
from scipy.linalg import expm,eigvalsh
from scipy.special import logsumexp
def matrices(L,v):
 I=np.eye(L);D=I-np.roll(I,1,axis=0);A=2*I-D@D.T
 B=np.block([[A,v*D],[v*D.T,0*I]])
 alpha=v*v
 W=np.block([[A-alpha*I,alpha*I],[(2-alpha)*I,alpha*I]])
 S=np.block([[I,0*I],[I,D/v]])
 assert np.linalg.norm(S@B-W@S)<1e-12 and np.linalg.matrix_rank(S)==2*L-1
 return B,W,A
def matrix(L,N,v,g,eps,kind):
 B,W,A=matrices(L,v)
 states=[s for s in combinations_with_replacement(range(3*L),N) if len(set(i for i in s if i>=2*L))==sum(i>=2*L for i in s)]
 idx={s:i for i,s in enumerate(states)}
 H=np.zeros((len(states),)*2);M=np.zeros((3*L,)*2);M[:2*L,:2*L]=B if not kind else W
 for i in range(L):
  M[i,2*L+i]=M[2*L+i,i]=g
  if kind:M[L+i,2*L+i]=g
 atom=np.array([sum(i>=2*L for i in s) for s in states])
 for a,s in enumerate(states):
  H[a,a]=3*N+(eps-3)*atom[a]
  for i in set(s):
   for j in np.flatnonzero(M[:,i]):
    if j>=2*L and j in s:continue
    t=list(s);t.remove(i);t.append(j)
    H[idx[tuple(sorted(t))],a]-=M[j,i]*np.sqrt(s.count(i)*t.count(j))
 return H,atom
def ED(L,N,beta,v=2**.5,g=.45,eps=.6,verbose=True):
 H,atom=matrix(L,N,v,g,eps,0)
 V,_=matrix(L,N,v,g,eps,1)
 assert np.allclose(H,H.T)
 if v<=np.sqrt(2):assert (V-np.diag(V.diagonal())).max()<1e-13
 ab=2*np.diag(H.diagonal())-abs(H)
 V0=np.where(atom[:,None]==atom[None,:],H,0.)
 en,U=np.linalg.eigh(H)
 Z=logsumexp(-beta*en)
 pr=np.exp(-beta*en-Z)
 meanN=np.dot(atom,(U**2)@pr)/L
 pairs=-.5*beta*np.sum(U*((H-V0)@U),axis=0)@pr
 void=np.exp(logsumexp(-beta*eigvalsh(V0))-Z)
 sign=np.exp(Z-logsumexp(-beta*eigvalsh(ab)))
 error=abs(np.trace(expm(-beta*V-Z*np.eye(len(V))))-1)
 assert error<5e-11
 # power moments supplement thermal trace check
 X=V/(4*N);Y=X.copy()
 for k in range(1,6):
  assert abs(Y.trace()-sum((en/(4*N))**k))<1e-8
  Y=Y@X
 if verbose:print(L,N,beta,v,len(H),pairs,meanN,void,sign,error,flush=True)
 return pairs,meanN,void,sign
if __name__=='__main__':
 print('L N beta v dim pairs atoms P0 sign relerr')
 for c in [(4,2,1),(4,4,2),(6,3,2),(6,3,4),(3,2,3),(5,2,1.5),(3,4,2.5)]:
  ED(*c)
 for v in [.3,1.1,1.6]:ED(5,2,1.3,v)
 for L in range(3,25):
  for v in [.25,1.,2**.5,1.6]:
   B,W,A=matrices(L,v)
   for x in [.01,.26,1,6]:
    R=expm(x*(B-2*np.eye(2*L)))[:L,:L]
    T=expm(x*(W-2*np.eye(2*L)))[:L]
    assert np.max(abs(R-T[:,:L]-T[:,L:]))<1e-9
    if v<=np.sqrt(2):assert R.min()>=-1e-13
    if L==6 and x==6 and v==1.6:print('beyond threshold',R[0,1]);assert R[0,1]<0
   if v==np.sqrt(2):
    e,u=np.linalg.eigh(B);G=u[:L,abs(e-2)<1e-9];assert np.allclose(G@G.T,2*np.linalg.inv(4*np.eye(L)-A))
 print('passed')
