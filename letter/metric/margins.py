import numpy as np
from scipy.special import gammainc
from itertools import permutations
def ratio(L,h,D=2,R=2):
    k=np.arange(L)*2*np.pi/L; u=D+2-2*np.cos(k)
    a,b,c=[D*gammainc(j,R*u)*fac/u**j for j,fac in [(1,1),(2,1),(3,2)]]
    var=2*b[0]/a[0]
    A,B,C=[np.fft.fft(v).real/L for v in [a,2j*np.sin(k)*b,2*np.cos(k)*b-4*np.sin(k)**2*c]]
    ind=np.arange((h+1)**(L-1))
    z=np.exp(2j*np.pi/(h+1)*(ind[None,:]//(h+1)**np.arange(L-1)[:,None]%(h+1)))
    z=np.vstack([z,np.ones(len(ind))]);f,g,s=np.prod(z,axis=0),0.,0.
    for i in range(L):
        a,b,c=[np.roll(v,i)@z for v in (A,B,C)]
        f,g,s=f*a**h, g*a**h+f*h*b*a**(h-1), s*a**h+(2*g*b+f*c)*h*a**(h-1)+(f*h*(h-1)*b*b*a**(h-2) if h>1 else 0)
    res=s.sum().real/f.sum().real/(L*h*var)
    assert abs(g.sum()/f.sum())<1e-7
    if h==1:
        p=t=0
        for perm in permutations(range(L)):
            i=(perm-np.arange(L))%L
            w=np.prod(A[i]);p+=w
            t+=w*((C[i]/A[i]-(B[i]/A[i])**2).sum()+(B[i]/A[i]).sum()**2)
        assert abs(t/p/(L*var)-res)<1e-8
    return res
for L in [3,4,6,8]:
    for h in ([1,4,16,48] if L<6 else ([1,4,8,12] if L==6 else [1,2,4])):
        print(L,h,ratio(L,h))
