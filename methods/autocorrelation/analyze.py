"""Autocorrelation times from block means. Usage: python3 analyze.py
Each line of a data file is: chain, block index (rings only), then block averages.
Rings: pairs, pairs^2, density, density^2, ... ; worms: M, M^2, emitters, order, work."""
import glob,re,os,numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)));rng=np.random.default_rng(11)
def load(f):
    z=np.loadtxt(f);return np.stack([z[z[:,0]==c][:,1:] for c in np.unique(z[:,0])])
def tau(x,x2,n,b=4):
    R=len(x);w=x.reshape(R,-1,b).mean(2).var(1,ddof=1)
    T=lambda i:n*b*w[i].mean()/(2*(x2[i].mean()-x[i].mean()**2))
    return T(np.arange(R)),np.std([T(rng.integers(0,R,R)) for _ in range(2000)])
for f in sorted(glob.glob('ring*/*.txt')):
    k=os.path.basename(f)[:-4].split('_');L,b=int(k[1]),float(k[2]);n=int(k[3]) if len(k)>3 else (240000 if b>=6 else 60000);a=load(f)
    m,e=[tau(a[:,:,i],a[:,:,i+1],n) for i in(1,3)]
    print(f'{f:34s} L={L} beta={b:g} chains={len(a)}  tau_m/L={m[0]/L:.3f}({m[1]/L:.3f})  tau_e/L={e[0]/L:.3f}({e[1]/L:.3f})')
for f in sorted(glob.glob('worm/*.txt')):
    l,a,b=os.path.basename(f)[:-4].split('_');l=int(l);x=load(f);n=max(3000,(12 if l<20 else 40)*l*l);t=tau(x[:,:,0],x[:,:,1],n);w=x[:,:,4].mean()/l/l
    print(f'{f:34s} l={l} a={a} beta={b}  tau*work/n={t[0]*w:.3f}({t[1]*w:.3f})')
