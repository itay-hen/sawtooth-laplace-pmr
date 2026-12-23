import numpy as np,glob,json
from ana import tau,fit,load
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
def get(p,L,b):
    for n in(1000000,400000,500000,300000):
        fs=glob.glob(f'ring2/{p}_{L}_{b}_{n}_*.dat')
        if len(fs)==16:return load(f'ring2/{p}_{L}_{b}_{n}_*.dat'),n
    fs=glob.glob(f'ring/{p}_{L}_{b}_*.dat')
    if len(fs)<16:return None,0
    return load(f'ring/{p}_{L}_{b}_*.dat'),240000 if b>=6 else 60000
res={}
S=[(L,2) for L in(16,32,64,128,256)]+[(16,b) for b in(1,3,4,5,6,8)]+[(32,4),(64,4)]
for p in('cycle','bridge','local'):
    for L,b in S:
        a,n=get(p,L,b)
        if a is None:continue
        r=[]
        for i in(1,3):
            x,x2=a[:,:,i],a[:,:,i+1];r.append(tau(x,x2,n,4)[:2]+(tau(x,x2,n,2)[0],tau(x,x2,n,8)[0]))
        res[p,L,b]=r;print(p,L,b,n,' m %.2f(%.2f) b2 %.2f b8 %.2f'%tuple(v/L for v in r[0]),' e %.2f(%.2f) b2 %.2f b8 %.2f'%tuple(v/L for v in r[1]),'mean %.4f(%.4f) %.6f(%.6f)'%(a[:,:,1].mean(),a[:,:,1].mean(1).std(ddof=1)/4,a[:,:,3].mean(),a[:,:,3].mean(1).std(ddof=1)/4))
    for k in(0,1):
        Ls=[16,32,64,128,256];print('  fit',p,'me'[k],'%.3f(%.3f) chi2 %.1f/%d'%fit(np.array(Ls,float),[res[p,L,2][k][0] for L in Ls],[res[p,L,2][k][1] for L in Ls]))
import pickle;pickle.dump(res,open('res.pkl','wb'))
W={}
for f in glob.glob('worm/*_0.dat'):
    l,a,b=f[5:].split('_')[:3];x=load(f'worm/{l}_{a}_{b}_*.dat');l=int(l);n=max(3000,(12 if l<20 else 40)*l*l)
    t=tau(x[:,:,0],x[:,:,1],n);w=x[:,:,4].mean();W[l,float(a),float(b)]=(t[0]*w/l/l,t[1]*w/l/l)
plt.rcParams.update({'font.size':8,'font.family':'serif','mathtext.fontset':'cm','axes.linewidth':.7})
fig,ax=plt.subplots(2,2,figsize=(6.8,4.7));C={'cycle':'#1f5a7a','bridge':'#c0762b','local':'#4c8c4a'};N={'cycle':'cycles','bridge':'return test','local':'hybrid'};M={'cycle':'o','bridge':'s','local':'^'}
for k in(0,1):
    A=ax[0,k]
    for p in C:
        Ls=[16,32,64,128,256];A.errorbar(Ls,[res[p,L,2][k][0]/L for L in Ls],[res[p,L,2][k][1]/L for L in Ls],color=C[p],marker=M[p],ms=4,lw=1,capsize=2,label=N[p])
    A.set_xscale('log',base=2);A.set_xticks(Ls);A.set_xticklabels(Ls);A.set_ylim(0);A.set_xlabel('$L$');A.set_ylabel([r'$\tau_m/L$',r'$\tau_e/L$'][k])
ax[0,0].legend(frameon=False)
A=ax[1,0]
for p in('cycle','local'):
    for k,ls,mf in((0,'-',None),(1,'--','white')):
        bs=[1,2,3,4,5,6,8];A.errorbar(bs,[res[p,16,b][k][0]/16 for b in bs],[res[p,16,b][k][1]/16 for b in bs],color=C[p],marker=M[p],ms=4,mfc=mf or C[p],lw=1,ls=ls,capsize=2,label=N[p]+[', $m$',', $e$'][k])
A.set_yscale('log');A.set_xlabel(r'$\beta t$');A.set_ylabel(r'$\tau/L$ at $L=16$');A.legend(frameon=False,fontsize=7)
A=ax[1,1]
for a,c,m in((.6,'#1f5a7a','o'),(1.,'#c0762b','s')):
    ls=[4,8,12,16,24,32];A.errorbar([l*l for l in ls],[W[l,a,6.][0] for l in ls],[W[l,a,6.][1] for l in ls],color=c,marker=m,ms=4,lw=1,capsize=2,label=f'$a={a:g}$')
A.set_xscale('log',base=2);A.set_ylim(0);A.set_xlabel(r'$n=\ell^2$');A.set_ylabel(r'$\tau_M\,\times$ work$/n$');A.legend(frameon=False,loc='lower right')
for A,l in zip(ax.flat,'abcd'):A.text(.03,.96,f'({l})',transform=A.transAxes,va='top') if l!='a' else A.text(.95,.96,'(a)',transform=A.transAxes,va='top',ha='right')
for A in ax.flat:A.spines[['top','right']].set_visible(False)
fig.tight_layout();fig.savefig('tex/figures/autocorrelation.pdf');fig.savefig('fig.png',dpi=130)
