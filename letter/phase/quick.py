import numpy as np,glob,sys
def free(L,B,v,m):
 k=np.arange(L)*2*np.pi/L
 c=np.cos(k);r=np.sqrt(c*c+v*(2-2*c))
 f=1/np.expm1(B*(3-m-np.r_[c+r,c-r]))
 return f.sum(),np.sum(f*(1+f))
def load(path):
 lab,L,B,e,g,v,m,r=path.split('/')[-1][:-4].split('_')
 return (lab,int(L),float(B),float(e),float(g),float(v),float(m),int(r)),np.loadtxt(path,ndmin=2)
if __name__=='__main__':
 for path in sorted(glob.glob('data/'+sys.argv[1]+'*.dat')):
    (l,L,B,e,g,v,m,r),a=load(path)
    s=a.mean(0);f,q=free(L,B,v,m)
    print('%s %2d %3g %.2f %.3f %4.3f %4.3f %5.3f %4.3f %5.4f %4.3f %5.4f %4.3f %4.1f'%(r,L,B,v,m,(s[0]+f)/L,s[2]/L,B/L*(s[1]-s[0]**2+q),s[6]*L/B,s[12+L//2],s[7],s[8],s[0+13],s[10]))
