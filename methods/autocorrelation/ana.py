import numpy as np,glob,sys
from collections import defaultdict
rng=np.random.default_rng(11)
def load(p):return np.stack([np.loadtxt(f) for f in sorted(glob.glob(p))])
def tau(x,x2,n,b=4):
    R,K=x.shape;z=x.reshape(R,-1,b).mean(2);w=z.var(1,ddof=1);
    def T(i):
        mu=x[i].mean();return n*b*w[i].mean()/(2*(x2[i].mean()-mu*mu))
    bs=[T(rng.integers(0,R,R)) for _ in range(2000)]
    vc=n*K*x.mean(1).var(ddof=1)/(2*(x2.mean()-x.mean()**2))
    return T(np.arange(R)),np.std(bs),vc
def fit(X,t,e):
    X=np.log(X);Y=np.log(t);w=(np.array(t)/np.array(e))**2;A=np.vstack([np.ones_like(X),X]).T
    C=np.linalg.inv(A.T@(w[:,None]*A));q=C@(A.T@(w*Y));chi=(w*(Y-A@q)**2).sum();return q[1],C[1,1]**.5,chi,len(X)-2
if __name__=='__main__':
    res={}
    for p in('cycle','bridge','local'):
        for L,b in [(L,2) for L in(16,32,64,128,256)]+[(16,b) for b in(1,3,4,5,6,8)]+[(32,4),(64,4)]:
            fs=glob.glob(f'ring/{p}_{L}_{b}_*.dat')
            if len(fs)<16:print('missing',p,L,b,len(fs));continue
            a=load(f'ring/{p}_{L}_{b}_*.dat');n=240000 if b>=6 else 60000
            m=tau(a[:,:,1],a[:,:,2],n);r=tau(a[:,:,3],a[:,:,4],n);res[p,L,b]=(m,r)
            print(p,L,b,'tau_m %.1f(%.1f) [%.1f]'%m,'tau_e %.1f(%.1f) [%.1f]'%r,'mean %.4f %.5f'%(a[:,:,1].mean(),a[:,:,3].mean()),'var_e*L %.3e var_m/L %.4f'%(L*(a[:,:,4].mean()-a[:,:,3].mean()**2),(a[:,:,2].mean()-a[:,:,1].mean()**2)/L))
        for k,nm in((0,'m'),(1,'e')):
            Ls=[L for L in(16,32,64,128,256) if (p,L,2) in res]
            print('  FIT L-exponent',p,nm,'%.3f(%.3f) chi2 %.1f/%d'%fit(np.array(Ls,float),[res[p,L,2][k][0] for L in Ls],[res[p,L,2][k][1] for L in Ls]))
    W={}
    for f in glob.glob('worm/*_0.dat'):
        l,a,b=f[5:].split('_')[:3];x=load(f'worm/{l}_{a}_{b}_*.dat');l=int(l);n=max(3000,(12 if l<20 else 40)*l*l)
        W[l,float(a),float(b)]=tau(x[:,:,0],x[:,:,1],n)+(x[:,:,4].mean(),(x[:,:,1].mean()-x[:,:,0].mean()**2)/l/l,x[:,:,0].mean()/l/l,x[:,:,0].mean(1).std(ddof=1)/12**.5/l/l)
    for k in sorted(W,key=lambda k:(k[2],k[1],k[0])):
        t,e,c,w,v,rho,re=W[k];print('worm',k,'tau %.1f(%.1f) [%.1f] work %.2f var/n %.3f'%(t,e,c,w,v),'tau*work/n %.3f(%.3f)'%(t*w/k[0]**2,e*w/k[0]**2),'M/n %.5f(%.5f)'%(rho,re))
    for a in(.6,1.):
        ls=[l for l in(8,12,16,24,32)];print('worm fit n-exponent',a,'%.3f(%.3f) chi2 %.1f/%d'%fit(np.array(ls,float)**2,[W[l,a,6.][0] for l in ls],[W[l,a,6.][1] for l in ls]))
