import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.ticker import FixedLocator
from pathlib import Path
root=Path('results')
def read(n):return pd.read_csv(root/(n+'.csv'))
c=read('bound_curve');t=read('threshold19').iloc[0];s=read('sweep19')
blue='#145985';teal='#007A6A';orange='#AA4612';ink='#182C40';gray='#637786'
plt.rcParams.update({'font.size':8.4,'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,'ytick.color':ink,'xtick.color':ink,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titleweight':'bold'})
def save(fig,name):
 for ext,dpi in [('png',360),('pdf',300),('tif',600)]:
  fig.savefig('figures/'+name+'.'+ext,dpi=dpi,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))
def budget(a,toc=False):
 x=c.epsilon*100;y=c.optical_ceiling*100
 a.set_ylim(21.8,47);a.set_xlim(0,.365);a.set_xticks([0,.1,.2,.3]);a.set_yticks([25,30,35,40,45])
 a.grid(axis='y',alpha=.2)
 a.plot(x,y,c=blue,lw=1.8)
 yy=t.count_floor*100
 a.axhline(yy,c=orange,lw=1.5,ls='--')
 a.fill_between(x,y,yy,where=y<yy,interpolate=True,color='#F6CBAD',alpha=.8)
 a.scatter([.25],[30.37752],c=blue,s=24,zorder=4)
 a.scatter([t.epsilon_limit*100],[yy],facecolors='white',edgecolors=orange,s=28,zorder=4)
 a.text(.125,43.2,'Optical ceiling',c=blue,fontsize=8.1,weight='bold')
 a.text(.010,34.6,'Edge floor',color=orange,fontsize=7.9,weight='bold')
 a.text(.358,34.6,'33.5%',ha='right',color=orange,fontsize=8.1,weight='bold')
 a.annotate('30.4%',(.25,30.37752),(.163,25.8),ha='center',weight='bold',color=blue,arrowprops={'arrowstyle':'-','color':blue,'lw':.9})
 a.set_xlabel('Density half-range (%)')
 a.set_ylabel('PAG count (% of blend)')
fig,(a,b)=plt.subplots(1,2,figsize=(6.70,3.19))
fig.subplots_adjust(left=.093,right=.978,bottom=.187,top=.84,wspace=.38)
budget(a)
a.set_title('(a)   Fixed iodine budget',size=9,pad=10,loc='left')
b.set_title('(b)   Full activation, no base',size=9,pad=10,loc='left')
b.set_yscale('log')
b.grid(axis='y',alpha=.2)
b.axhline(.25,color=gray,ls='--',lw=1)
b.text(.1255,.315,'0.25% limit',ha='right',fontsize=7.4,color=gray)
for g,w,col,o in [(.9,-.00045,blue,'o'),(1.,.00045,teal,'s')]:
 p=s[s.g==g];pos=p.lower>0.00005
 b.scatter(p.rho[pos]+w,p.lower[pos]*100,label='g = %.2f'%g,color=col,s=21,marker=o,zorder=4)
 b.scatter(p.rho[~pos]+w,np.full(sum(~pos),.005),c=col,s=16,marker='v')
b.set_ylim(.003,70);b.set_xlim(.0925,.1275)
b.set_yticks([.01,.1,1,10],labels=['0.01','0.1','1','10'])
b.set_xticks([.095,.105,.115,.125])
b.set_xlabel('PAG number density (nm$^{-3}$)')
b.set_ylabel('Lower limit on blocked rows (%)')
b.legend(frameon=False,loc='upper right',handletextpad=.3,fontsize=7.8,borderaxespad=.2)
save(fig,'Fig3')
fig,a=plt.subplots(figsize=(3.32,1.84));fig.subplots_adjust(left=.175,right=.967,bottom=.263,top=.824)
budget(a,True);a.set_title('Iodine-limited EUV resist model',size=9,pad=5)
a.tick_params(axis='both',labelsize=7);a.set_ylabel('Relative PAG count (%)',fontsize=7.5,labelpad=2)
a.set_xlabel('Density half-range (%)',fontsize=7.5,labelpad=1)
save(fig,'TOC_ACS')
