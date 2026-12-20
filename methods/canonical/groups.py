"""Exact-arithmetic check of rooted PMR classes in Laplace space.
No use of the sampler code or of the isospectral decomposition.
v=t=g=epsilon=1, omega=3. Here flat point v=sqrt(2)
is reached by diagonal rescaling of physical edge modes to rational entries.
"""
import sympy as sp
from functools import lru_cache
from itertools import combinations_with_replacement as comb
from math import sqrt
L=3;N=2;I=sp.eye(L);Z=sp.zeros(L)
D=I-I[:,[1,2,0]];A=2*I-D*D.T
# In unnormalized creation-monomial basis, departure has multiplicity n.
@lru_cache(None)
def basis(n):return list(comb(range(2*L),n))
@lru_cache(None)
def op(n,k,j): # create if k=+1, else annihilate
 old=basis(n);new=basis(n+k);m=sp.zeros(len(new),len(old))
 for b,t in enumerate(old):
  u=list(t)
  if k==-1:
   if j not in u:continue
   u.remove(j)
  else:u.append(j)
  m[new.index(tuple(sorted(u))),b]=t.count(j) if k==-1 else 1
 return m
@lru_cache(None)
def matrix(dir,alpha):
 # physical edge similarity multiplying edge coordinates by v
 if not dir:return sp.Matrix.vstack(A.row_join(D),(alpha*D.T).row_join(Z))
 return sp.Matrix.vstack((A-alpha*I).row_join(alpha*I),((2-alpha)*I).row_join(alpha*I))
@lru_cache(None)
def R(dir,alpha,n,s):
 m=matrix(dir,alpha);K=sp.zeros(len(basis(n)))
 if n:
  for i in range(2*L):
   for j in range(2*L):
    if m[i,j]:K+=m[i,j]*op(n-1,1,i)*op(n,-1,j)
 return ((s+N-n+3*n)*sp.eye(K.rows)-K).inv()
def weight(start,letters,dir,alpha,params):
 n=N-start.bit_count();P=R(dir,alpha,n,params[0]);state=start
 for i,s in zip(letters,params[1:]):
  k=1 if (state>>i)&1 else -1
  T=op(n,k,i)
  if dir and k==1:T=T+op(n,k,i+L)
  state^=1<<i;n+=k
  P=R(dir,alpha,n,s)*T*P
 assert state==start
 return sp.trace(P)
def words(start,w=(),now=None):
 if now==None:now=start
 if now==start:yield w
 if len(w)<4:
  for i in range(L):
   h=now^(1<<i)
   if h.bit_count()<=N:yield from words(start,w+(i,),h)
number=0;zero=0
for alpha in [1,2]:
 for start in range(1<<L):
  if start.bit_count()>N:continue
  for w in words(start):
   for params in ([7]*(1+len(w)),list(range(6,7+len(w)))):
    x,y=[weight(start,w,d,alpha,params) for d in (0,1)]
    assert x==y and x>=0
    number+=1;zero+=int(x==0)
    if start==1 and w==(0,1,1,0) and params[0]==7:print('alpha',alpha,'start',start,'flips',w,'weight',x)
print('exact rational labelled class comparisons',number,'zero',zero)
