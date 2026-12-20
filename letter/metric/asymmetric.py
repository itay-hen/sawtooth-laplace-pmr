"""Conditional total displacement for unequal margins, L=3, Delta=R=2."""
import numpy as np
from scipy.special import gammainc
# P(n jumps before freezing, freeze by 2) = 2^(-n-1) P(n+1,8).
# Track the mass, signed first moment and raw second moment for each residue.
q=np.zeros((3,3));p=np.zeros_like(q);p[0,0]=1
for n in range(97):
 q+=p*2.**(-n-1)*gammainc(n+1,8)
 a,b,c=p
 p=sum(np.roll(np.array([a,b+t*a,c+2*t*b+a]),t,axis=1)/2 for t in [-1,1])
q/=1-np.exp(-4)
var=(1-5*np.exp(-4))/(1-np.exp(-4))
np.testing.assert_allclose(q.sum(1),[1,0,var],atol=2e-14)
def moments(h,u,reflection=False):
 # Source multiplicities and target histogram. Third target count is implicit.
 source=[h+u,h,h-u]
 B=[h,h-u,h+u]
 if reflection:
  source=[h+2*u,h-u,h-u]
  B=[h-2*u,h+u,h+u]
 T=np.zeros((3,B[0]+1,B[1]+1));T[0,0,0]=1
 for i,num in enumerate(source):
  for _ in range(num):
   V=np.zeros_like(T)
   for j in range(3):
    r,s=int(j==0),int(j==1)
    a,b,c=q[:,(j-i)%3]
    x,y,z=T[:,:T.shape[1]-r,:T.shape[2]-s]
    V[0,r:,s:]+=a*x
    V[1,r:,s:]+=a*y+b*x
    V[2,r:,s:]+=a*z+2*b*y+c*x
   T=V
 mass,f,g=T[:,-1,-1]; assert mass>0
 return mass,f/mass,(g/mass-(f/mass)**2)/(3*h*var)
if __name__=='__main__':
 print('h u probability mean conditional_variance_ratio')
 for j in [2,3,4,5,6]:
  print(j**3,j**2,*moments(j**3,j**2))
 np.testing.assert_allclose(moments(1,0)[2],.66925,atol=.00001)
