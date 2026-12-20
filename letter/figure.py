import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
import pandas as pd
p.rcParams.update({'font.size':8,'lines.linewidth':1.3,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#788b99','axes.labelcolor':'#153848','axes.titlecolor':'#153848','axes.titleweight':'bold','legend.frameon':False,'legend.fontsize':7,'axes.titlesize':8,'xtick.color':'#355366','ytick.color':'#355366','pdf.fonttype':42,'xtick.major.size':2,'ytick.major.size':2,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':1})
blue,teal,red,gold='#1c4672','#008878','#c34732','#ce8a18'
fig,(a,b)=p.subplots(1,2,figsize=(3.38,1.48),layout='constrained',gridspec_kw={'width_ratios':[1.05,1]})
a.set(xlim=(-.4,3.45),ylim=(-1.25,1.43));a.axis('off')
for i in range(4):
 a.plot([i,i],[0,-.67],color=gold,lw=1.6)
 if i<3:
    a.plot([i,i+1],[0,0],color=blue)
    a.plot([i,i+.5],[0,.78],color=blue)
    a.plot([i+.5,i+1],[.78,0],ls='--',color=red)
    a.scatter(i+.5,.78,marker='s',s=22,color=teal,zorder=3)
 a.scatter(i,0,s=33,color=blue,zorder=3)
 a.scatter(i,-.67,s=30,edgecolor=gold,facecolor='white',lw=1.4,zorder=3)
a.text(1.5,1.08,'edge photon',ha='center',color=teal,fontsize=7)
a.text(1.5,-1.13,'two-level emitter',ha='center',color='#8e5b12',fontsize=7)
a.text(1.5,-.28,r'$-1$',color=blue,ha='center',fontsize=7);a.text(3.15,-.35,'$g$',color='#8e5b12');a.text(.0,.55,'$-$',color=blue);a.text(.87,.55,'$+$',color=red)
x=np.linspace(0,np.pi,200)
for d,c in [(1,red),(2,blue),(8,teal)]:
 y=np.sqrt(d/(d+2-2*np.cos(x)))
 b.plot(x,y,color=c)
 b.text(3.17,y[-1],str(d),va='center',color=c,fontsize=7)
b.set(xlabel='Momentum $k$',xlim=(0,3.5),ylim=(.38,1.04),xticks=[0,np.pi/2,np.pi],xticklabels=['0',r'$\pi/2$',r'$\pi$'],ylabel=r'Amplitude $f(k)$')
fig.savefig('orbitals.pdf')
fig,(a,b)=p.subplots(1,2,figsize=(7.03,2.33),layout='constrained')
s=pd.read_csv('metric/summary.csv')
for ax in [a,b]:
 ax.grid(axis='y',color='#dfe7eb',lw=.6);ax.set_axisbelow(True)
a.plot([0,1.05],[0,.45*1.05],lw=1.2,c='#293848',ls='--',label=r'$g\,\mathfrak{g}_{kk}(0)$')
for mu,c,m,w in [(.94,red,'s',14),(.96,blue,'o',32),(.98,teal,'^',127)]:
 z=s.query("label=='metric' and mu==@mu")
 a.errorbar(1/z.Delta,z.ratio,z.seRatio,label=rf'$\rho\simeq{w}$',color=c,fmt=m,ms=4,capsize=2,lw=1)
a.set(xlim=(0,1.07),ylim=(0,.48),xlabel=r'Photon quantum metric $\mathfrak{g}_{kk}(0)=1/\Delta$',xticks=[0,.125,.25,.5,.75,1],ylabel=r'$D/\sqrt{\rho}$',title='(a)   Tuning the flat-band geometry')
a.legend(loc='upper left',ncol=1,handlelength=1.5)
f=pd.read_csv('phase/results.csv')
for L,c,m in [(8,gold,'^'),(16,blue,'o'),(12,teal,'s')]:
 z=f.query('lab=="sat" and L==@L').sort_values('n')
 b.errorbar(z.n,z.Ds,z.Ds_se,label=f'$L={L}$',ls='-',color=c,fmt=m,ms=3.5,capsize=1.6,lw=1)
z=f.query("lab=='deep' and mu>.9")
b.errorbar(z.n,z.Ds,z.Ds_se,label='Colder runs',color=red,fmt='D',ms=3,capsize=2,lw=1)
b.axhline(.225,ls='--',lw=1.2,c='#293848')
b.set(xscale='log',xlabel=r'Excitations per cell $\rho$',ylabel=r'$D/\sqrt{\rho}$',title=r'(b)   Equal site energies, $\Delta=2$',ylim=(.085,.24))
b.text(1.55,.228,r'$g/2$',fontsize=7)
b.legend(loc='lower right',handlelength=1.2)
fig.savefig('metric.pdf')
