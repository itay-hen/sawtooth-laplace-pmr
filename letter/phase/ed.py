import numpy as np, scipy.linalg as la,glob
from itertools import combinations_with_replacement
from quick import free
def system(L,N,v,theta):
    basis=[s for s in combinations_with_replacement(range(3*L),N) if len(set(t for t in s if t>=2*L))==sum(t>=2*L for t in s)]
    idx={s:i for i,s in enumerate(basis)}
    H=np.zeros((len(idx),)*2,complex);V=np.zeros((3*L,)*2,complex)
    for i in range(L):
        j=(i+1)%L
        V[j,i]=-np.exp(1j*theta/L);V[i,L+i]=-np.sqrt(v);V[j,L+i]=np.sqrt(v)*np.exp(1j*theta/L)
        V[i,2*L+i]=-.45
    V+=V.T.conj()
    O=np.zeros((len(idx),)*2);a=np.zeros(len(idx));nn=a.copy()
    for i,s in enumerate(basis):
        n=sum(t>=2*L for t in s)
        H[i,i]=3*N-2.4*n;a[i]=n;nn[i]=(2*L in s and 2*L+1 in s)
        for p in set(s):
            for q in np.flatnonzero(V[:,p]):
                if q>=2*L and q in s:continue
                out=list(s);out.remove(p);out.append(q)
                H[idx[tuple(sorted(out))],i]=V[q,p]*np.sqrt(s.count(p)*out.count(q))
        if 2*L in s and 2*L+1 not in s:
            out=list(s);out.remove(2*L);out.append(2*L+1)
            O[idx[tuple(sorted(out))],i]=1
    return H,a,nn,O
L=3;B=64;m=.34
def calc(v,theta):
    result=np.zeros(7)
    for N in range(7):
        H,a,nn,O=system(L,N,v,theta)
        if not theta:H=H.real
        e,U=la.eigh(H,subset_by_index=(0,min(30,len(H)-1)))
        w=np.exp(-B*(e-N*m));z=w.sum()
        if len(H)>31: assert w[-1]*len(H)<1e-16
        f=abs(U)**2@w;result+=np.array([z,N*z,N*N*z,a@f/L,((U.conj()*(O@U)).real.sum(axis=0))@w,nn@f,z*(N==L)])
    return result
for v in [1,2]:
    r=calc(v,0);u=r/r[0]
    second=lambda d:2*np.log(r[0]/calc(v,d)[0])/d**2
    w2=(4*second(.01)-second(.02))/3
    eq=np.r_[u[1]/L,(u[2]-u[1]**2)*B/L,u[3:],w2*L/B]
    blocks=[]
    for p in sorted(glob.glob(f'data/ed_*_0.45_{v}_*.dat')):
        blocks.extend(np.loadtxt(p))
    b=np.array(blocks)
    def obs(b):
        s=b.mean(axis=0);f,q=free(L,B,v,m)
        return np.array([(s[0]+f)/L,B*(s[1]-s[0]**2+q)/L,s[2]/L,s[13],s[15],s[7],s[6]*L/B])
    qm=obs(b); err=np.std([obs(np.delete(b,i,axis=0)) for i in range(len(b))],axis=0)*np.sqrt(len(b)-1)
    print(v,'Z',r[0],' ED QMC err pulls')
    print(np.column_stack([eq,qm,err,(qm-eq)/err]),flush=True)
