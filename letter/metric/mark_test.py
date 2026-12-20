"""Test the virtual marked-emission identity at finite N and beta.
A completely integrated mark sums over all endpoints. Independent physical
photon sectors after the cut carry N-1-w particles, w extra full time wraps.
"""
from itertools import combinations_with_replacement
import numpy as np
from scipy.integrate import quad
L=3
D=2.
g=.45
B=3.
R=.65
N=3
def basis(n):
    return [s for s in combinations_with_replacement(range(3*L),n)
            if all(i<2*L or i!=j for i,j in zip(s,s[1:]))]
def mat(n,terms,change):
    src=basis(n)
    dest={s:i for i,s in enumerate(basis(n+change))}
    M=np.zeros((len(dest),len(src)))
    for c,s in enumerate(src):
        for x,y,w in terms:
            if x not in s or (y is not None and y>=2*L and y in s):continue
            z=list(s);z.remove(x)
            if y is not None:z.append(y)
            M[dest[tuple(sorted(z))],c]+=w*np.sqrt(s.count(x)*(1 if y is None else z.count(y)))
    return M
def block(n):
    t=[]
    for i in range(L):
        j=(i+1)%L
        t.extend([(i,j,-1.),(L+i,i,-np.sqrt(D)),(L+i,j,np.sqrt(D)),(2*L+i,i,-g)])
    u=mat(n,t,0)
    return u+u.T+np.diag([sum(2 if v<L else D if v<2*L else -.4 for v in s) for s in basis(n)])
e,v=zip(*[np.linalg.eigh(block(n)) for n in range(N+1)])
Z=sum(np.exp(-B*e[N]))
def check(i,j):
    w=[(2*L+i,j,1.),(2*L+i,L+j,1/np.sqrt(D)),(2*L+i,L+(j-1)%L,-1/np.sqrt(D))]
    A=v[N].T@mat(N,w,0)@v[N]
    lhs=g*np.exp(-B*e[N])@np.diag(A)/Z
    rhs=0.;short=0.
    for n in range(1,N+1):
        def s(k):return v[n-1].T@mat(n,[(2*L+k,None,1)],-1)@v[n]
        T=s(i)*s(j)
        def f(x):return (g*g/Z)*(np.exp(-x*e[n-1])@T@np.exp(-(B-x)*e[n]))
        rhs+=quad(f,0,B,epsabs=1e-13)[0]
        if n==N:short=quad(f,0,R)[0]+quad(lambda x:(1+R-x)*f(x),R,1+R)[0]
    print(i,j,'mark',lhs,'cut',rhs,'excluded',short,'err',abs(lhs-rhs))
    assert abs(lhs-rhs)<1e-10 and 0<=short<=lhs
for j in range(L):check(0,j)
