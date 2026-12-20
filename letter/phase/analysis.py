from checkn import groups
from quick import free
import numpy as np, pandas as pd
from functools import lru_cache
np.seterr(over='ignore',divide='ignore',invalid='ignore')
@lru_cache(None)
def bath(L,B,v,m,N):
    # analytic grand factor + canonical coefficients vs twist
    def gen(t):
        c=np.cos((np.arange(L)*2*np.pi+t)/L);r=np.sqrt(c*c+v*(2-2*c))
        x=np.exp(-B*(3-m-np.r_[c+r,c-r]))
        z=np.zeros(N+1);z[0]=1.
        for b in x:
            for i in range(1,N+1):z[i]+=z[i-1]*b
        return np.r_[-np.log1p(-x).sum(),z]
    a=gen(0);d=.005
    second=lambda h:2*(a-gen(h))/h**2
    w=(4*second(d)-second(2*d))/3
    return w[0]*L/B,a[1:],w[1:]
def summary(k,s):
    lab,L,B,e,g,v,m=k
    A=12+2*(L//2+1); z=4*L+1;h=s[A:]
    has=len(h)==3*z
    J=L
    if lab in ('deep','comm') and m<.9:J=L//2 if m<.5 else 2*L
    D0,F,G=bath(L,B,v,m,J+1 if has and m<.9 else 0)
    f,q=free(L,B,v,m)
    rho=(s[0]+f)/L; ne=s[2]/L
    D=L/B*s[6]+D0
    cr=s[13+L//2:A]
    S=np.fft.rfft(np.r_[cr,cr[(L-1)//2:0:-1]]).real
    x=dict(n=rho,atom=ne,ph=rho-ne,kap=B/L*(s[1]-s[0]**2+q),W=s[5],D=D,D0=D0,Ds=D/np.sqrt(rho),Dn=D/rho,C1=s[13],Cr=s[12+L//2],Spi=S[-1],Smax=max(S[1:]),Sv=S[-1]/L,PL=s[7],work=s[10])
    if lab=='mode':x.update(U=h[0],Frac=h[0]/((rho-ne)*L))
    if has and m<.9:
        p=np.convolve(h[:z],F)[:J+2]
        w=(np.convolve(h[z:2*z],F)+np.convolve(h[:z],G))[:J+2]
        pm,pj,pp=p[J-1:J+2];a=m+np.log(pm/pj)/B;b=m-np.log(pp/pj)/B
        dj=L/B*w[J]/pj
        x.update(J=J,Prob=pj/F.sum(),lo=a,hi=b,gap=b-a,LD=L*(b-a),Dj=dj,K=np.pi*np.sqrt(dj/(L*(b-a))))
    return pd.Series(x,dtype=float)
def run(k,chains):
    c=np.asarray(chains);r,b,_=c.shape
    tot=c.mean((0,1));y=summary(k,tot)
    def jack(blocks):
        n=len(blocks)
        s=pd.DataFrame([summary(k,(n*tot-x)/(n-1)) for x in blocks])
        return s.std(ddof=0,skipna=False)*np.sqrt(n-1)
    a=jack(c.mean(1));z=jack(c.reshape(r*(2 if b%2==0 else 3),-1,len(tot)).mean(1))
    err=pd.concat([a,z],axis=1).max(axis=1,skipna=False)
    half=b//2
    dr=summary(k,c[:,-half:].mean((0,1)))-summary(k,c[:,:half].mean((0,1)))
    return dict(**dict(zip(['lab','L','B','e','g','v','mu'],k)),r=r,bins=b,**y.to_dict(),**err.add_suffix('_se').to_dict(),**dr.add_suffix('_drift').to_dict())
if __name__=='__main__':
    df=pd.DataFrame([run(k,c) for k,c in sorted(groups().items()) if len(c)>=2])
    df.replace([np.inf,-np.inf],np.nan).to_csv('results.csv',index=False,float_format='%.11g')
