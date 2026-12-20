"""Independent diagonalization and checks of the projected walk and the free trace."""
from run import *
from itertools import combinations_with_replacement
from scipy.linalg import expm
from scipy.special import comb
import csv
def sector(l,a,n,Beta,mu):
    # Physical Fock basis, no Markov realization. Spin orbitals are hard-core.
    L,_=edges(l); B=matrices(l,a)[0];F=len(B)
    T=np.zeros((F+L,F+L))
    T[:F,:F]=np.eye(F)*Omega-B
    for i in range(L):
        T[i,F+i]=T[F+i,i]=-g
        T[F+i,F+i]=eps
    states=[s for s in combinations_with_replacement(range(F+L),n) if
           all(i<F or i!=j for i,j in zip(s,s[1:]))]
    loc={s:i for i,s in enumerate(states)}
    H=np.zeros((len(states),)*2);N=np.zeros(len(states))
    for j,s in enumerate(states):
        N[j]=sum(i>=F for i in s)
        for i in set(s):
            H[j,j]+=T[i,i]*s.count(i)
            for k in np.flatnonzero(T[:,i]):
                if k==i or (k>=F and k in s):continue
                x=list(s);x.remove(i);x.append(k)
                H[loc[tuple(sorted(x))],j]=T[k,i]*np.sqrt(s.count(i)*x.count(k))
    assert np.allclose(H,H.T)
    e,U=np.linalg.eigh(H)
    w=np.exp(Beta*(mu*n-e))
    return np.r_[w.sum()*np.array([1,n,n*n]),N@(U**2@w)]
def ed(a):
    t=sum(sector(1,a,n,12,.35) for n in range(10))
    _,N,N2,Ne=t/t[0]
    # Jensen on the local JC lower polaritons after h >= I.
    j=np.arange(10,400)
    b=comb(j+5,5,exact=False)*np.exp(-12*(.65*j-.4-2*np.sqrt(.04+g*g*j/2)))
    print('dimer',a,'Z',t[0],'tail through 399',b.sum())
    return np.array([N/2,Ne/2,6*(N2-N*N)])
def test(l,a):
    B,r,nu=matrices(l,a)
    L,E=edges(l);m=len(E);q=len(nu)
    if a==1:nu[0]=0
    W=np.zeros(((q+1)*L,)*2);W[:L,:L]=B[:L,:L]-r.sum()*np.eye(L)
    for j in range(q):
        k=slice((j+1)*L,(j+2)*L)
        W[:L,k]=r[j]*np.eye(L);W[k,:L]=nu[j]*np.eye(L);W[k,k]=-nu[j]*np.eye(L)
    J=np.tile(np.eye(L),(q+1,1));s=2.7
    diff=[]
    for x in [.001,.1,1,8,20]:
        P=expm(x*B)[:L,:L];D=expm(x*W)[:L]@J
        diff.append(np.abs(D-P).max())
        assert P.min()>-1e-12 and np.max(abs(P.sum(1)-1))<1e-11
    det=lambda A:np.linalg.slogdet(s*np.eye(len(A))-A)[1]
    err=abs(det(B)-det(W)-(m-L)*np.log(s+Delta).sum())
    assert err<1e-10 and max(diff)<1e-10
    print(f'graph {l}  load {a}   kernel {max(diff):.3g}   logdet {err:.3g}')
def analysis():
    with open('summary.csv','w') as o:
        writer=csv.writer(o);writer.writerow('side load beta mu n atom kappa pairs steps n_se atom_se kappa_se pairs_se steps_se'.split())
        for l,a,b,m in jobs():
            L,f,cfg=setup(l,a,b,m)
            c=np.stack([np.loadtxt(f'raw/{l}_{a}_{rep}.dat') for rep in range(8)])
            def obs(s):
                y,z,t,p,w=s
                return np.array([(y+f[0])/L,t/L,b*(z-y*y+f[1])/L,p/L,w])
            x=c.mean(axis=1)
            def jack(x):
                return np.std([obs((x.sum(0)-y)/(len(x)-1)) for y in x],0)*np.sqrt(len(x)-1)
            err=np.maximum(jack(x),jack(c.reshape(16,-1,5).mean(1)))
            y=obs(x.mean(0));writer.writerow([l,a,b,m,*y,*err])
            print(l,a,' '.join(f'{u:.6g}({v:.2g})' for u,v in zip(y,err)))
            if l==1:
                target=ed(a);print('ED',target,'pulls',(y[:3]-target)/err[:3])
if __name__=='__main__':
    for l in [1,3,6]:
        for a in [.6,1]:test(l,a)
    analysis()
