"""Figure 7. Plot only measured values and endpoint counts from the frozen replay."""
from pathlib import Path
import os
import pandas as pd, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parent
os.chdir(root)
dest=root/'figures'
dest.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':('Arial' if any(f.name=='Arial' for f in font_manager.fontManager.ttflist) else 'DejaVu Sans'),'font.size':8.2,'pdf.fonttype':42,'axes.linewidth':.6,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'xtick.major.width':.55,'xtick.major.size':2.5,'axes.labelpad':3,'xtick.labelsize':7.7,'ytick.labelsize':7.8})
ink='#20272b';red='#b1442f';blue='#27567c';grey='#74818a';rule='#c7ced1'
fig=plt.figure(figsize=(7.15,7.27))
q=pd.read_csv('external/preferred.csv'); g=pd.read_csv('external/comparators.csv')
z=pd.read_csv('systems/results/systems_summary.csv').iloc[2:].reset_index(drop=True)
def label(x,y,letter,title):
    fig.text(x,y,letter,fontsize=12,weight='bold',va='baseline')
    fig.text(x+.032,y,title,fontsize=9.1,weight='bold',va='baseline')
label(.014,.972,'a','One analogue, two starting compounds')
label(.510,.972,'b','JAK1 potency across starting compounds')
ax=fig.add_axes([.096,.655,.363,.237])
a=pd.read_csv('external/entities.csv').set_index('id').loc[['M702649','M702708','M702716']]
ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlim(206,4280);ax.set_ylim(155,18000)
ax.spines['left'].set_visible(True)
ax.grid(True,color='#e4e7e9',linewidth=.45)
xx=np.linspace(160,4900,100)
ax.fill_between(xx,xx/3,3*xx,color='#eef0f1',zorder=-2)
ax.plot(xx,xx*10,ls=(0,(3,2)),color=grey,lw=.8)
for j,ap,co,offset,ha in [(0,'2',red,(6,-2),'left'),(2,'70',blue,(0,-13),'center')]:
    r=a.iloc[j]
    ax.annotate('',xy=(860,8706),xytext=(r.v1,r.v2),arrowprops=dict(arrowstyle='-|>',color=co,lw=1.25,mutation_scale=9,shrinkA=4,shrinkB=5))
    ax.scatter(r.v1,r.v2,s=22,color=co,zorder=5)
    ax.annotate('Ex. '+ap,(r.v1,r.v2),xytext=offset,textcoords='offset points',ha=ha,va='center',color=co,weight='bold')
ax.scatter(860,8706,marker='D',s=24,zorder=6,color=ink)
ax.annotate('Ex. 62',(860,8706),xytext=(-6,4),textcoords='offset points',ha='right',weight='bold')
ax.text(218,2840,'10×',color=grey,fontsize=7.5)
ax.set_xticks([300,1000,3000],labels=['300','1,000','3,000']);ax.set_yticks([200,1000,10000],labels=['200','1,000','10,000']);ax.minorticks_off()
ax.set_xlabel('JAK1 IC$_{50}$ (nM)');ax.set_ylabel('JAK2 IC$_{50}$ (nM)')
fig.text(.097,.922,'US20240360157',color=ink,fontsize=8)
fig.text(.102,.568,'2 to 62    −0.42 log',color=red,fontsize=8.1)
fig.text(.283,.568,'70 to 62    +0.45 log',color=blue,fontsize=8.1)
ax=fig.add_axes([.647,.622,.322,.302])
lab=['A3','A47','B55','B172','B186','B189','B217','M669954','M702690','M702708']
assert set(lab)==set(g[~g.patent.eq('US12398141')].partner)
a2=pd.read_csv('external/entities.csv').set_index('id')
ax.set_xlim(-1.15,1.55);ax.set_ylim(9.65,-.65)
ax.axvline(0,color=ink,lw=.75)
for x in [-.3,.3]:ax.axvline(x,color=rule,lw=.6,ls='--')
for y in [1.5,6.5,7.5]:ax.axhline(y,color='#e0e4e6',lw=.5)
labels=[]
for i,code in enumerate(lab):
    v=np.sort(q[q.partner==code].delta_p)
    name={'M669954':'C · '+a2.loc['M669954','ligand'].split('Example ')[-1].lstrip('0'),'M702690':'D · 44','M702708':'D · 62'}.get(code,code[0]+' · '+code[1:])
    labels.append(name)
    ax.plot([v[0],v[-1]],[i,i],lw=.8,color=grey,zorder=0)
    ax.scatter(v,np.full(len(v),i),c=np.where(v<0,red,blue),s=12,linewidths=.25,edgecolors='white')
ax.set_yticks(range(len(lab)),labels=labels)
ax.tick_params(axis='y',length=0,pad=5)
ax.set_xticks([-1,-.5,0,.5,1,1.5]);ax.set_xlabel('ΔpIC$_{50}$ (JAK1)')
label(.014,.510,'c','Loss of intended-target potency')
label(.546,.510,'d','Dependence on the starting compound')
short={'PI3Ka':'PI3Kα','PI3Kb':'PI3Kβ','PI3Kd':'PI3Kδ','PI3Kg':'PI3Kγ','MAOA':'MAO-A','MAOB':'MAO-B'}
def nm(s):return short.get(s,s)
for left,flag,den,num,accent in [(.213,'loss_fraction','preferred','losses',red),(.570,'switch_fraction','multi','switches',blue)]:
    ax=fig.add_axes([left,.075,.232 if left<.5 else .312,.396])
    ax.set_xlim(-1,101);ax.set_ylim(15.65,-.7)
    ax.set_xticks([0,25,50,75,100]);ax.set_yticks([]);ax.xaxis.grid(True,color='#dddfe1',linewidth=.45);ax.set_axisbelow(True)
    for y in np.arange(1.5,15,2):ax.axhline(y,color=rule,lw=.42)
    for i,r in z.iterrows():
        if left<.5:ax.text(-6,i,nm(r.intended)+' / '+nm(r.counter),ha='right',va='center',fontsize=7.55)
        if r[den]:
            x=100*r[flag]
            ax.plot([0,x],[i,i],lw=1.05,color=accent,zorder=2)
            ax.scatter(x,i,s=15,edgecolors=accent,facecolors=accent if r[den]>=10 else 'white',linewidths=.82,zorder=3,clip_on=False)
        ax.text(105,i,f"{r[num]}/{r[den]}" if r[den] else '—',va='center',fontsize=7.45,color=ink)
    ax.set_xlabel('Loss among preferred comparisons (%)' if left<.5 else 'Switch among multi-start groups (%)',fontsize=7.9)
fig.text(.018,.015,'Intended / counter-target',fontsize=7.3,color=ink)
fig.text(.568,.015,'Open symbols indicate fewer than 10 observations.',fontsize=7.25,color=ink)
fig.savefig(dest/'Figure_7.pdf')
fig.savefig(dest/'Figure_7.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
fig.savefig(dest/'Figure_7.png',dpi=360)
fig.savefig(dest/'fig7_preview.png',dpi=145)
