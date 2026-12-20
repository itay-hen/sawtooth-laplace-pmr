from checkn import *
def edge(k,a):
 l,L,B,e,g,v,m=k; S=a.mean(0);h=S[14+L:];z=4*L+1
 j=1 if m>.6 else -1
 p=h[L+j]; n=h[L]
 if not p*n:return np.nan,np.nan,p,n
 return m-j*np.log(p/n)/B,L/B*(h[z+L+j]/p-h[z+L]/n)*L,p,n
if __name__=='__main__':
 for k,a in sorted(groups('hole,part,edge').items()):
    if k[0]=='edge' and k[-1]<.7:continue
    x=np.array([edge(k,t) for t in a])
    print(k[0],k[1],int(k[2]),'%.6f %.6f %.4f %.3f %.3f'%(x.mean(0)[0],x.std(0,ddof=1)[0]/np.sqrt(len(x)),*x.mean(0)[1:]))
