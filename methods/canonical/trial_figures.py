import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from pathlib import Path
import numpy as np,csv
mpl.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','pdf.fonttype':42,'mathtext.fontset':'dejavusans','axes.spines.top':False,'axes.spines.right':False})
dest=Path('../figures')
ink,green,orange,blue,purp='#143951','#007E69','#B94915','#196EA8','#814586'
def diagram():
 fig,ax=plt.subplots(figsize=(3.4,2.38))
 ax.axis('off');ax.set(xlim=(-.17,1.27),ylim=(-.65,8.2))
 ax.text(-.16,7.78,'Site',va='center',color=ink)
 ax.text(.5,7.78,'Imaginary time',va='center',ha='center',color=ink)
 ax.add_patch(Rectangle((0,.5),1,2,color='#FCEADB',lw=0))
 for i in range(1,8):
  ax.text(-.085,8-i,str(i),ha='center',va='center')
  ax.plot([0,1],[8-i]*2,color='.77',lw=.65)
 for x,label in [(0,'0'),(1,r'$\beta$')]:
  ax.plot([x,x],[.48,7.5],color=ink,lw=.7)
  ax.text(x,.24,label,va='top',ha='center')
 def loop(seq,c):
  for (s,a,b),(e,x,_) in zip(seq,seq[1:]+seq[:1]):
   ax.plot([a,b],[8-s]*2,lw=4,color=c,solid_capstyle='butt')
   if x<b:x+=1
   for off in (0,-1):
    xx=np.linspace(b,x,121)
    yy=np.linspace(8-s,8-e,121)
    if s==e:
     sign=-1 if s==5 and a>.5 else 1
     yy+=sign*.28*np.minimum(1.,np.minimum(xx-b,x-xx)/.085)
    line,=ax.plot(xx+off,yy,lw=1.15,color=c,ls=(0,(2.1,1.6)))
    line.set_clip_path(Rectangle((0,.48),1,7.02,transform=ax.transData))
 loop([(1,.1,.27),(2,.58,.77)],blue)
 loop([(3,.21,.49),(4,.70,.87)],green)
 loop([(5,.08,.18)],purp);loop([(5,.59,.8)],purp)
 loop([(6,.21,.45)],orange);loop([(7,.53,.77)],orange)
 for y,txt,c in [(6.5,'A',blue),(4.5,'B',green),(3,'C, D',purp),(1.5,'sum',orange)]:
  ax.text(1.04,y,txt,va='center',color=c,fontweight='bold')
 fig.subplots_adjust(0,0,1,1);fig.savefig(dest/'retained.pdf');plt.close(fig)
def production():
 survey={(int(r['case']),r['program']):r for r in csv.DictReader(open('production.csv'))}
 rep={(int(r['case']),r['obs']):r for r in csv.DictReader(open('cycle_primary.csv')) if r['cycles']=='32'}
 fig,axs=plt.subplots(1,3,figsize=(7.05,2.98))
 def dot(ax,x,j,k,c,mark):
  r=rep[j,k];y,l,h=[float(r[q]) for q in ('R','low','high')]
  ax.errorbar(x,y,yerr=[[y-l],[h-y]],fmt=mark,color=c,ms=4.4,capsize=2.7,lw=1.3,zorder=6)
 for i,ax in enumerate(axs):
  ax.set_yscale('log');ax.axhline(1,color='.4',ls='--',lw=.85)
  ax.grid(axis='y',which='major',color='.91',lw=.55)
  ax.set_title(['(a)   Exchange pairs','(b)   Emitter density','(c)   Hybrid at $L=16$'][i],fontsize=9,loc='left')
  if i==0:ax.set_ylabel('Cost relative to cycles')
  if i<2:
   ids=[2,3,4,5,6,8]
   for m,label,c,mark in [('hen','Direct',purp,'o'),('heat','Replacement + avg.',orange,'D'),('bridge','Return test',blue,'^'),('local','Hybrid',green,'s')]:
    ax.plot(range(6),[float(survey[j,m][['ratio_m','ratio_rho'][i]]) for j in ids],marker=mark,ms=3.6,mfc='white',lw=1,c=c,label=label)
   for x,j in [(4.29,6),(5.29,8)]:dot(ax,x,j,'me'[i],ink,'s')
   ax.set(ylim=(.049,5000),xlim=(-.27,5.64),xlabel='$L=N$')
   ax.set_xticks(range(6),[4,8,16,32,64,128])
   ax.set_yticks([.1,1,10,100,1000],['0.1','1','10','100','1000'])
  else:
   for q,mark,c,lab,dx,k in [('ratio_m','o',ink,'Pairs',.30,'m'),('ratio_rho','s',green,'Density',.60,'e')]:
    ax.plot(range(4),[float(survey[j,'local'][q]) for j in (4,7,9,10)],lw=1.1,marker=mark,mfc='white',ms=4,c=c,label=lab)
    dot(ax,3+dx,10,k,c,mark)
   ax.set(ylim=(.065,5),xlim=(-.2,3.92),xlabel=r'$\beta t$')
   ax.set_xticks(range(4),[2,4,6,8])
   ax.set_yticks([.1,.2,.5,1,2,5],['0.1','0.2','0.5','1','2','5'])
   ax.legend(loc='upper left',fontsize=7,frameon=False,ncol=2,handlelength=1,columnspacing=.7,handletextpad=.4)
 h,l=axs[0].get_legend_handles_labels()
 fig.legend(h+[Line2D([],[],color=ink,ls='',marker='s',ms=4)],l+['Hybrid, 32 controls (95%)'],loc='lower center',ncol=5,fontsize=7.9,frameon=False,columnspacing=1,handlelength=1.5)
 fig.subplots_adjust(left=.092,right=.988,bottom=.268,top=.895,wspace=.35)
 fig.savefig(dest/'production.pdf');plt.close(fig)
if __name__=='__main__':
 diagram();production()
