import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
from scipy.linalg import expm
from scipy.special import gammainc
mpl.rcParams.update({'font.size':9.1,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'lines.linewidth':1.55,'axes.titleweight':'bold','axes.titlesize':9.8,'legend.fontsize':8,'legend.frameon':False,'axes.labelcolor':'#1a3446','xtick.color':'#385260','ytick.color':'#385260','axes.edgecolor':'#91a1ab'})
blue,teal,rust,gold='#154870','#00796e','#b13d22','#c68818'
def canvas(n):
    fig,axes=plt.subplots(1,n,figsize=(7.02,2.32),layout='constrained')
    for a in axes:a.grid(axis='y',color='#dde5e9',lw=.7);a.set_axisbelow(True)
    return fig,axes
fig,(a,b,c)=canvas(3)
a.axis('off');a.set(xlim=(-1.46,1.46),ylim=(-1.2,1.85),aspect='equal')
a.set_title('(a)  Signed hops')
p=np.array([[-1,0],[1,0],[0,1.25],[-1,-.87],[1,-.87]])
for i,j,t,x,y,col in [(0,1,'+1',0,-.19,blue),(0,2,r'$+\sqrt{2}$',-.89,.8,blue),(1,2,r'$-\sqrt{2}$',.9,.8,rust),(0,3,'g',-.78,-.46,teal),(1,4,'g',.78,-.46,teal)]:
    a.plot(*p[[i,j]].T,color=col,lw=2,ls='--' if col==rust else '-')
    a.text(x,y,t,ha='center',va='center',color=col)
for k,(x,y) in enumerate(p):
    a.add_patch(Circle((x,y),.18,color=blue if k<3 else teal,zorder=3))
    a.text(x,y,['1','2','b','i','j'][k],color='white',ha='center',va='center',zorder=4)
a.text(0,-.87,'emitters',ha='center',va='center',fontsize=8,color=teal)
x=np.linspace(0,4,240)
for v,col,ls in [(.6,blue,'--'),(1,teal,'-'),(1.2,rust,'-.')]:
    h=np.sqrt(2*v)
    B=np.array([[-1,1,h],[1,-1,-h],[h,-h,-2]])
    b.plot(x,[expm(t*B)[0,1] for t in x],ls,c=col,label=rf'$\chi={v}$')
b.axhline(0,c='#8596a1',lw=.6)
b.set(title='(b)  Projected kernel',xlabel=r'Gap $x$',ylabel=r'$[P e^{xB}P^T]_{21}$',xlim=(0,4))
b.legend(loc='lower left',labelspacing=.2,handlelength=1.5,borderpad=.1)
c.set_title('(c)  Positive paths')
c.axis('off');c.set(xlim=(-1.56,1.56),ylim=(-1.45,1.68),aspect='equal')
for i in [-1,1]:
    for y,t,col in [(.78,'A',teal),(-.68,'R',gold)]:
        c.add_patch(Circle((i,y),.27,color=col))
        c.text(i,y,t+('1' if i<0 else '2'),ha='center',va='center',color='white',fontsize=8)
    c.annotate('',(i,-.36),(i,.47),arrowprops=dict(arrowstyle='->',color=gold,lw=1.6))
    c.text(i*.77,.05,'2',va='center',ha='center',color='#906213')
c.annotate('',(.67,.78),(-.67,.78),arrowprops=dict(arrowstyle='<->',color=teal,lw=1.6))
c.text(0,1.04,'1',ha='center',color=teal)
c.text(0,-1.3,'Sum final flags',ha='center',fontsize=8)
fig.savefig('figures/triangle.pdf')
fig,(a,b)=canvas(2)
x=np.linspace(0,6,500);u=np.exp(-x)
k=u*(1-u)*(10*u-1)/22
a.plot(x,k,c=blue);a.axhline(0,c='0.4',lw=.7)
a.fill_between(x,0,k,where=k<0,color=rust);a.axvline(np.log(10),ls=':',color=rust)
a.set(xlabel=r'Photon time $x$',ylabel=r'$K_{21}(x)$',title='(a)  Resolved photon interval')
ax=a.inset_axes([.49,.39,.47,.48])
mask=x>2;ax.plot(x[mask],k[mask],c=rust,lw=1.2);ax.axhline(0,c='0.4',lw=.7)
ax.set(xticks=[2.5,4,6],yticks=[-.001,0],ylim=(-.0014,.0008));ax.tick_params(labelsize=7)
for n,col,l in [(1,blue,'A'),(2,teal,'B')]:
    E=np.arange(1,4)
    y=(gammainc(n,x[:,None]*E)*np.array([-1.,11.,-10.])/22/E**n).sum(1)
    b.plot(x,y,color=col,label='$'+l+'_{21}$')
b.set(xlabel=r'Combined time $y$',title='(b)  After time integration',ylabel='Block weight')
b.legend(loc='lower right')
fig.savefig('figures/blocks.pdf')
