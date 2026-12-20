from stats import *
from coldstats import cold
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.linalg import expm
from audit import matrices
mpl.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.6,'ytick.major.width':.6,'axes.labelpad':2,'xtick.major.pad':2,'ytick.major.pad':2,'lines.linewidth':1.3})
ink='#143650';teal='#007C76';red='#BA3F24';gold='#F4AD26'
fig=plt.figure(figsize=(3.38,3.2))
a=fig.add_axes([.0,.63,1,.36]);a.set_xlim(-.8,3.85);a.set_ylim(-.84,.95);a.axis('off')
def edge(i,j,col,ls='-'):a.plot([i[0],j[0]],[i[1],j[1]],color=col,ls=ls,lw=1.8,zorder=1)
def node(x,y,c):a.add_patch(Circle((x,y),.076,fc=c,ec='white',lw=.5,zorder=3))
for i in range(-1,4):
 edge((i,0),(i+1,0),ink);edge((i,0),(i+.5,.65),teal);edge((i+.5,.65),(i+1,0),red,'--');node(i+.5,.65,'#73798A')
for i in range(4):
 edge((i,0),(i,-.52),ink);node(i,0,ink)
 a.plot(i,-.52,'D',ms=6,color=gold,mec=ink,mew=.6)
a.text(-.78,.725,'(a)',weight='bold');a.text(1.5,-.21,'$t$',ha='center',color=ink)
a.text(.12,.41,'$v$',ha='right',color=teal);a.text(.91,.41,'$-v$',ha='left',color=red)
a.text(2.1,-.37,'$g$');a.text(1.5,-.78,'two-level emitters',ha='center',color=ink,fontsize=7.5)
a=fig.add_axes([.168,.139,.787,.455]);x=np.linspace(0,5,151)
for v,c,ls,label in [(1,ink,':','1'),(2**.5,teal,'-','\\sqrt{2}'),(1.6,red,'--','1.6')]:
 B=matrices(6,v)[0];r=[expm((B-2*np.eye(12))*s)[0,1] for s in x]
 a.plot(x,r,color=c,ls=ls,label='$v/t='+label+'$')
a.axhline(0,color='.5',lw=.55);a.set(xlim=(0,5),ylim=(-.27,.26),xlabel='$t x$',ylabel='$K_{01}(x)$',yticks=[-.2,-.1,0,.1,.2]);a.text(-.2,1.025,'(b)',weight='bold',transform=a.transAxes)
a.legend(loc='lower left',frameon=False,ncol=1,fontsize=7,borderaxespad=0.12,handlelength=2,labelspacing=.3)
fig.savefig('walk.pdf')
fig,ax=plt.subplots(2,1,figsize=(3.38,3.16));fig.subplots_adjust(left=.187,bottom=.135,right=.953,top=.925,hspace=.56)
def val(name):
 if name in ['test0','test1']:
  i=int(name[-1]);m,e,_,_=cold(i)
  return 64,8+2*i,m[1],e[1]
 if name=='size12':name='test5' 
 x=read(name);z,se=stats(x[:,:,9]);return x[0,0,0],x[0,0,2],z,se
a,b=ax
for sel,col,m in [(['size13','size09','size14','size15','size16','size17'],ink,'o'),(['test2','test0','test1'],red,'s')]:
 L,B,Y,E=np.array(list(map(val,sel))).T
 a.errorbar(B,Y,yerr=E,fmt=m+'-',color=col,ms=4,mec='white',mew=.5,label='$L=%d$'%L[0],lw=1.05)
a.set(xticks=[1,2,4,6,8,10],xlabel='$\\beta t$',ylabel='Emitter density',ylim=(.33,.70))
a.text(-.21,1.035,'(a)',weight='bold',transform=a.transAxes)
a.legend(frameon=False,loc='lower right',fontsize=7.4,ncol=1,handlelength=1.5,labelspacing=.25)
L,B,Y,E=np.array([val(f'size{i:02d}') for i in range(5,13)]).T
b.errorbar(L,Y,yerr=E,fmt='o-',ms=4,color=teal,mec='white',mew=.45,lw=1.1)
b.set(xscale='log',xlabel='Number of cells $L$',ylabel='Emitter density',ylim=(.427,.454),yticks=[.43,.44,.45])
b.set_xticks(L,[str(int(l)) for l in L],fontsize=7.3);b.minorticks_off()
b.text(-.21,1.035,'(b)',weight='bold',transform=b.transAxes);b.text(.92,.73,'$\\beta t=2$',ha='right',transform=b.transAxes)
fig.savefig('density.pdf')
