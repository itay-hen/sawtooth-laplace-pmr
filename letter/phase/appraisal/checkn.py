from quick import *
from collections import defaultdict
def groups(labels='*'):
 data=defaultdict(list)
 for label in labels.split(','):
    for path in sorted(glob.glob(f'data/{label}_*.dat')):
        key,a=load(path)
        data[key[:-1]].append(a)
 return data
def calc(k,a):
    label,L,B,e,g,v,m=k; x=a.mean(0);h=x[14+L:];z=4*L+1
    if len(h)!=3*z: return
    pm,p,pp=h[L-1:L+2]
    if min(pm,p,pp)<=0:return
    lower=m+np.log(pm/p)/B;upper=m-np.log(pp/p)/B
    rho=L/B*h[z+L]/p
    return (L,v,m,lower,upper,(lower+upper)/2,(upper-lower)*L,rho,np.pi*np.sqrt(rho/L/(upper-lower)))
if __name__=='__main__':
 for k,a in sorted(groups(sys.argv[1]).items()):
    u=calc(k,np.vstack(a))
    if u: print(' '.join('%6.4f'%b for b in u))
