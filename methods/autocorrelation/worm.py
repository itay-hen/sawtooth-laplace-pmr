import sys,subprocess,random,time;sys.path.insert(0,'src')
import run
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def cfg(l,a,b):
    # rates only; the free photon trace is not needed for M
    import numpy as np
    L,E=run.edges(l);c=np.sqrt(a*np.array([1.,2.]));nu,U=np.linalg.eigh(np.diag(run.Delta)-np.outer(c,c));r=(U.T@c)**2
    if a==1:nu[0]=0.
    rows=[[L,len(E),2],[b,run.eps,run.g,run.Omega,.45],*E,*zip(r,nu)]
    return '\n'.join(' '.join(map(str,x)) for x in rows)+'\n'
J=[(l,a,6) for l in(4,8,12,16,24,32) for a in(.6,1.)]+[(8,a,b) for b in(3,12) for a in(.6,1.)]
def do(t):
    l,a,b,r=t;f=Path(f'worm/{l}_{a}_{b}_{r}.dat')
    if f.exists():return
    s=12 if l<20 else 40
    x=['src/graph',61000000+1000*J.index((l,a,b))+r,200*l*l+10000,40,max(3000,s*l*l),r%2]
    f.write_text(subprocess.run(list(map(str,x)),input=cfg(l,a,b),capture_output=True,text=True,check=True).stdout)
if __name__=='__main__':
    T=[(*j,r) for j in J for r in range(12)];random.Random(6).shuffle(T);t=time.time()
    with ThreadPoolExecutor(5) as e:list(e.map(do,T))
    print('worm',time.time()-t)
