import csv
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.75,'lines.linewidth':1.7})
with open('calibrated.csv') as f: data=list(csv.DictReader(f))
fig,ax=plt.subplots(1,2,figsize=(6.55,2.87))
fig.subplots_adjust(left=.088,right=.975,bottom=.202,top=.76,wspace=.28)
for a,k,title in zip(ax,['ratio_m','ratio_density'],['Emitter photon pairs','Emitter density']):
 a.set_yscale('log');a.set_ylim(.72,7000);a.set_yticks([1,10,100,1000],['1','10','100','1000'])
 a.grid(axis='y',which='major',color='#dce3e5',lw=.65)
 for m,name,c,marker in [('pmr','Full replay','#AD4529','o'),('hen','UPMR','#185BAD','D'),('trace','Root sum','#785395','^'),('factor','Root + shuffle','#006D68','s'),('cycle','Cycles','#24384E','')]:
  vals=[float(r[k]) for r in data if r['method']==m and r['case'] in 'efgh']
  a.plot(range(4),vals,marker=marker,label=name,color=c,markersize=4.6,ls='--' if m=='pmr' else '-',markerfacecolor='white' if m=='pmr' else c)
 a.set_xticks(range(4),['8','16','32','64'])
 a.set_xlabel('Cells at unit filling');a.set_title(title,fontsize=10.5,pad=5)
fig.legend(*ax[0].get_legend_handles_labels(),loc='upper center',ncol=5,frameon=False,fontsize=9,handlelength=1.8,columnspacing=1.1)
fig.savefig('cost.pdf')
