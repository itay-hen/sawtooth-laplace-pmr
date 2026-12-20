import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from itertools import combinations_with_replacement
def energy(L,N,v=2):
  # single particle hops with creation/annihilation occupation factors
  states=[s for s in combinations_with_replacement(range(3*L),N) if all(x<2*L or x!=y for x,y in zip(s,s[1:]))]
  where={x:i for i,x in enumerate(states)}
  moves=[[] for _ in range(3*L)]
  for i in range(L):
    for j,k,w in [(i,(i+1)%L,-1),(i,i+L,-np.sqrt(v)),((i+1)%L,i+L,np.sqrt(v)),(i,i+2*L,-.45)]:
        moves[j].append((k,w));moves[k].append((j,w))
  D=len(states);a=np.zeros(D);row=[];col=[];val=[]
  fac=np.sqrt(np.arange((N+1)**2))
  for i,s in enumerate(states):
    a[i]=sum(x>=2*L for x in s)
    for x in set(s):
        for y,w in moves[x]:
            if y<x or y>=2*L and y in s:continue
            t=list(s);t.remove(x);t.append(y)
            row.append(i);col.append(where[tuple(sorted(t))]);val.append(w*fac[s.count(x)*t.count(y)])
  h=coo_matrix((val,(row,col)),shape=(D,D)).tocsr()
  del row,col,val,where,states
  h=h+h.T;h.setdiag(3*N-2.4*a)
  e,u=eigsh(h,k=1,which="SA",tol=2e-11,ncv=36,v0=np.random.default_rng(6028).normal(size=D))
  return D,e[0],a@(u[:,0]**2)/L,np.linalg.norm(h@u-e[0]*u)
for L in [3,4,5,6]:
    es=[]
    for N in [L-1,L,L+1]:
        a=energy(L,N);es.append(a[1]); print(L,N,*a,flush=True)
    print("edges",L,*np.diff(es),np.diff(es,2)[0],flush=True)
