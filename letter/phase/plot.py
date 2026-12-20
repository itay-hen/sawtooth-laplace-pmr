import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
f=pd.read_csv("results.csv")
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#93a2ad','axes.labelcolor':'#113249','axes.titlecolor':'#113249','axes.titleweight':'bold','legend.frameon':False,'legend.fontsize':8,'axes.titlesize':10,'xtick.color':'#355366','ytick.color':'#355366','pdf.fonttype':42})
blue,teal,red,gold='#1c4672','#008878','#c34732','#ce8a18'
def pts(a,s,x,y,c,marker,label,ls='-'):
 d=f.query(s).sort_values(x)
 a.errorbar(d[x],d[y],d[y+'_se'],color=c,fmt=marker,ls=ls,label=label,lw=1.15,ms=3.6,capsize=1.8,mew=.85)
def grid(n=2,w=7.05,h=2.5):
 fig,axes=plt.subplots(1,n,figsize=(w,h),layout='constrained')
 for a in axes:a.grid(axis='y',color='#dfe7eb',lw=.7);a.set_axisbelow(True)
 return fig,axes
fig,(a,b)=grid()
for l,c,s in [(8,gold,'^'),(16,teal,'s'),(32,blue,'o')]:
 q=f'lab=="eos" and L=={l}'
 pts(a,q,'mu','n',c,s,f'L = {l}');pts(b,q,'mu','D',c,s,f'L = {l}')
for ax in [a,b]:
 ax.axvspan(.4785,.756,alpha=.09,color=teal)
 ax.axvline(.307557,ls=':',c=red,lw=1);ax.set_xlabel(r'Chemical potential $\mu/t$')
a.set(ylabel='Excitations per cell',title='A   Unit-filling plateau');a.legend(loc='upper left')
b.set(ylabel=r'Twist response $D/t$',title='B   Loss and recovery of stiffness')
fig.savefig('scan.pdf')
fig,(a,b)=grid()
for L,c,s in [(12,gold,'^'),(24,teal,'s'),(48,blue,'o'),(64,red,'D')]:
 pts(a,f'lab=="bkt" and L=={L}','v','K',c,s,f'L = {L}')
a.axhline(2,ls=':',color='k',lw=1);a.set(xlabel=r'Frustration $\alpha=(v/t)^2$',ylabel=r'$K_L$ at unit filling',title='A   Finite-size diagnostic')
a.legend(ncol=2,loc='lower left',handlelength=1.2)
for m,c,s,t in [(.378,blue,'o',r'$\rho\approx 1/2$'),(.62,red,'s',r'$\rho=1$'),(.834,teal,'^',r'$\rho\approx 2$'),(.94,gold,'D',r'$\rho\approx 14$')]:
 pts(b,f'lab=="mode" and mu=={m}','L','Frac',c,s,t)
b.set(xlabel='Cells',ylabel='Uniform fraction of photons',title='B   Momentum occupation',ylim=(0,1.08),xticks=[8,16,32,48]);b.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.24),columnspacing=1.5,handlelength=1)
fig.set_size_inches(7.05,2.91);fig.savefig('order.pdf')
fig,(a,b)=grid()
for v,c,s in [(1,blue,'o'),(1.8,teal,'s'),(2,red,'^')]:
 pts(a,f'lab in ["sat","off"] and L==16 and v=={v}','n','D',c,s,rf'$\alpha={v}$')
a.set(xscale='log',yscale='log',xlabel=r'Excitations per cell $\rho$',ylabel=r'$D/t$',title='A   Dispersive and flat photons')
a.legend(loc='upper left',handlelength=1.3)
for L,c,s in [(8,gold,'^'),(16,blue,'o'),(12,teal,'s')]:
 pts(b,f'lab=="sat" and L=={L}','n','Ds',c,s,f'L = {L}')
pts(b,'lab=="deep" and mu>.9','n','Ds',red,'D','colder checks','none')
b.axhline(.225,ls=':',lw=1.2,c='#202f36')
b.set(xscale='log',xlabel=r'Excitations per cell $\rho$',ylabel=r'$D/(t\sqrt{\rho})$',title='B   Flat-band scaling',ylim=(.085,.24))
b.text(1.55,.228,r'$g/(2t)$',fontsize=8)
b.legend(loc='lower right',handlelength=1.2)
fig.savefig('response.pdf')
