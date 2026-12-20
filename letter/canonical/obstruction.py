"""Finite checks of steps in the analytic obstruction, not a basis search."""
import numpy as np
from itertools import combinations
from audit import matrices
rng=np.random.default_rng(18301)
# Direct hard-core amplitudes versus the missing double occupations in (S).
for m in range(2,11):
 U=np.linalg.qr(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))[0]
 P=np.array([np.outer(U[a],U[b])+np.outer(U[b],U[a]) for a,b in combinations(range(m),2)]).reshape(-1,m*m)
 J=np.einsum('ai,aj->aij',U,U).reshape(m,-1)
 model=np.eye(m*m)+np.eye(m*m).reshape(m,m,m,m).transpose(0,1,3,2).reshape(m*m,m*m)-2*J.conj().T@J
 assert np.max(abs(P.conj().T@P-model))<1e-12
# Test the permutation and row budget on every involution for a range of L.
checked=0
for L in range(18,61):
 B,W,A=matrices(L,np.sqrt(2))
 assert (abs(np.linalg.eigvalsh(B)-2)<1e-9).sum()==L
 for a in range(L+2):
  p=np.arange(L)
  if a<L:p=(a-p)%L
  elif a==L and L%2==0:p=(p+L//2)%L
  else:continue
  U=np.zeros((L,L),complex)
  for i,j in enumerate(p):
   if j==i:U[i,i]=1
   if j>i:
    z=np.exp(1j*rng.uniform(-np.pi,np.pi))
    U[np.ix_([i,j],[i,j])]=np.array([[z,1j*z],[z.conjugate(),-1j*z.conjugate()]])/np.sqrt(2)
  assert np.allclose(U@U.T,np.eye(L)[p])
  T=U.conj().T@A@U
  assert np.max(abs(T.imag))<1e-12
  assert max((abs(T)>1e-10).sum(1))<=4
  unseen=set(range(L))
  while unseen:
   c=set();q=[unseen.pop()]
   while q:
    i=q.pop();c.add(i);adj=unseen.intersection(np.flatnonzero(abs(T[i])>1e-10));q.extend(adj);unseen-=adj
   assert len(c)>=(L-2)/2
  checked+=1
print('involutions checked',checked)
# Maximum pair coverage for a proper support under integer budget m.
for m in range(5,1000):
 # convexity maximizes by concentrating the cost in m-2 and 2
 assert (m-1)*(m-2)//2+3<m*(m-1)//2
print('hard-core identities, orbit sizes, row bounds and pair budgets passed')
