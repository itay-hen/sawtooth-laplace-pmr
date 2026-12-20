import numpy as np,csv
from pathlib import Path
from metrics import stats
from clocks import jobs
from launch import cases
from matplotlib import pyplot as plt
import matplotlib
matplotlib.use('Agg')
def analyze():
 d={}; times={}; total=0
 for j,m,L,N,B in jobs():
  s=d[j,m]=stats(m,j)
  x=s['raw']; assert x.shape==(10,80,10) and np.isfinite(x).all()
  n=60032 if m=='heat' else 60000
  total+=10*80*n
  us=[]
  for h in range(5):
   f=Path(f'clock/{m}_{j}_{h}.txt')
   steps=int(f.read_text().splitlines()[0].split()[-2])
   us.append(np.mean(np.loadtxt(f)[:,9])*1.e6/steps)
  times[j,m]=np.array(us)
  s['us']=np.median(us)
  s['cost']=s['us']*n*800*1.e-6*s['err']**2
  s['batch']=s['us']*n*800*1.e-6*s['se']**2
  s['half']=(x[:,40:,[1,3]].mean((0,1))-x[:,:40,[1,3]].mean((0,1)))/(2*s['err'])
 print('retained',total)
 print('Max split Rhat',max(x['rh'].max() for x in d.values()),'max half shift proxy',max(abs(x['half']).max() for x in d.values()))
 with open('production.csv','w') as f:
  out=csv.writer(f,lineterminator='\n')
  out.writerow('case L N beta program m rho se_m se_rho rhat_m rhat_rho wall_retained calibr_us cost_m cost_rho ratio_m ratio_rho single_m single_rho accept order_or_cycles spread_m spread_rho half_m half_rho pull_m pull_rho min_us max_us'.split())
  for j,m,L,N,B in jobs():
   x=d[j,m];c=d[j,'cycle']
   rat=x['cost']/c['cost'];alt=x['batch']/c['batch']
   pull=(x['mu']-c['mu'])/np.hypot(x['err'],c['err'])
   out.writerow([j,L,N,B,m,*x['mu'],*x['err'],*x['rh'],x['T'],x['us'],*x['cost'],*rat,*alt,x['a'],x['mean'],*x['sd'],*x['half'],*pull,min(times[j,m]),max(times[j,m])])
   print(j,m,'%.4f'%x['us'],*['%.5g'%i for i in rat], 'single',alt.round(3),'pull',pull.round(2),'mean',x['mu'].round(7),x['err'].round(7))
 return d,times
def figure(d):
 plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42})
 fig,axs=plt.subplots(1,3,figsize=(7.1,2.92))
 for i,ax in enumerate(axs):
  ids=[2,3,4,5,6,8] if i<2 else [4,7,9,10]
  xx=np.arange(len(ids))
  ax.set_yscale('log');ax.axhline(1,color='.36',ls='--',lw=.8)
  ax.grid(axis='y',which='major',color='.9',lw=.5)
  ax.spines[['right','top']].set_visible(False)
  ax.set_xticks(xx,[cases[j][0 if i<2 else 2] for j in ids])
  ax.set_xlabel(r'$L=N$' if i<2 else r'$\beta t$')
  ax.set_title(['(a)  Exchange pairs','(b)  Emitter density','(c)  Cooling,  $L=16$'][i],fontsize=9)
  if i==0:ax.set_ylabel('Cost relative to cycles')
  if i<2:
   for m,label,c,mark in [('hen','Direct UPMR','#825093','o'),('heat','Root heat bath','#bc4b28','D'),('bridge','Return test','#2166a0','^'),('local','Isolated arcs','#00806b','s')]:
    y=np.array([d[j,m]['cost'][i]/d[j,'cycle']['cost'][i] for j in ids])
    ax.plot(xx,y,marker=mark,ms=4,lw=1.35,c=c,label=label)
   ax.set_ylim(.035,5000)
   ax.set_yticks([.1,1,10,100,1000],['0.1','1','10','100','1000'])
  else:
   for a,mark,c,lab in [(0,'o','#174454','Pairs'),(1,'s','#00806b','Density')]:
    ax.plot(xx,[d[j,'local']['cost'][a]/d[j,'cycle']['cost'][a] for j in ids],lw=1.3,marker=mark,ms=4,c=c,label=lab)
   ax.set_ylim(.06,6);ax.set_yticks([.1,.2,.5,1,2,5],['0.1','0.2','0.5','1','2','5'])
   ax.legend(loc='upper left',fontsize=7,frameon=False,ncol=2,handlelength=1,columnspacing=.7,handletextpad=.4)
 fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=4,fontsize=8,frameon=False,bbox_to_anchor=(.39,-.012),columnspacing=1)
 fig.subplots_adjust(left=.095,right=.983,bottom=.29,top=.89,wspace=.34)
 fig.savefig('production.pdf');plt.close(fig)
def recheck():
 u=[]
 for m in ['heat','cycle']:
  x=np.stack([np.loadtxt(f) for f in sorted(Path('recheck').glob(m+'_*.dat'))])[:,:,[1,3]]
  M=len(x);n=x.shape[1]
  assert M==(16 if m=='heat' else 10)
  err=[x.mean(1).std(0,ddof=1)/np.sqrt(M)]
  for k in (1,4,8):
   z=x.reshape(M,-1,k,2).mean(2)
   err.append(np.linalg.norm(z.std(1,ddof=1),axis=0)/M/np.sqrt(z.shape[1]))
  mu=x.mean((0,1));s=np.max(err,axis=0);print('repeat',m,mu,s);u.append((mu,s))
 print('repeat deviation',(u[0][0]-u[1][0])/np.hypot(u[0][1],u[1][1]))
if __name__=='__main__':
 d,t=analyze();figure(d)
 if len(list(Path('recheck').glob('*.dat')))==26:recheck()
