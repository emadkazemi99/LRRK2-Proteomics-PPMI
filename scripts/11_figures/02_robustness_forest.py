from pathlib import Path
import math
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

src = Path('work/outputs/project314_revision/PROJECT314_LRRK2_SUPPLEMENTARY_TABLES_REVISED_FINAL.xlsx')
out = Path('work/PROJECT314_CSF_ROBUSTNESS_FOREST_300DPI.png')

proteins = ['ITGB2', 'TLR3', 'GPNMB', 'TMEM106A', 'PRL', 'CHIT1']
models = ['Primary age/sex-adjusted', 'Disease-duration-adjusted',
          'Disease-duration-plus-LEDD-adjusted', 'SAA-adjusted', 'G2019S-restricted']
labels = dict(zip(models, ['Primary', 'Duration-adjusted', 'Duration + LEDD',
                           'SAA-adjusted', 'G2019S-restricted']))

ws = openpyxl.load_workbook(src, read_only=True, data_only=True)['S7_CSF_Robustness']
rr = list(ws.iter_rows(values_only=True)); h = {v:i for i,v in enumerate(rr[0])}
d = {}
for r in rr[1:]:
    if r[h['Protein']] in proteins and r[h['Model']] in models:
        d[(r[h['Protein']], r[h['Model']])] = dict(
            fc=float(r[h['log2FC']]), lo=float(r[h['CI_low']]),
            hi=float(r[h['CI_high']]), fdr=float(r[h['BH_FDR']]))
if len(d) != 30: raise RuntimeError('Locked robustness rows are incomplete.')

rec = [(p,m,d[(p,m)],pi,mi) for pi,p in enumerate(proteins) for mi,m in enumerate(models)]
n=len(rec); ys=list(range(n,0,-1)); bottom=.25; top=n+2.3; header_y=n+1.7
xmin=math.floor((min(v['lo'] for _,_,v,_,_ in rec)-.10)*10)/10
xmax=math.ceil((max(v['hi'] for _,_,v,_,_ in rec)+.10)*10)/10

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
                     'font.size':8.5,'axes.linewidth':.65})
fig=plt.figure(figsize=(7.25,9.35),facecolor='white')
gs=GridSpec(1,5,figure=fig,width_ratios=[.58,1.50,.70,.88,3.08],wspace=0)
axp,axa,axf,axq,axr=[fig.add_subplot(gs[0,i]) for i in range(5)]
axes=[axp,axa,axf,axq,axr]

for ax in axes:
    ax.set_ylim(bottom,top); ax.set_yticks([]); ax.tick_params(left=False,labelleft=False)
    for s in ax.spines.values(): s.set_visible(False)
for ax in axes[:4]: ax.set_xlim(0,1); ax.set_xticks([])
axr.set_xlim(xmin,xmax)

# Full-width alternating bands, including the negative forest-plot region.
for pi in range(len(proteins)):
    gy=ys[pi*5:(pi+1)*5]; y0=min(gy)-.5; y1=max(gy)+.5
    if pi%2==1:
        for ax in axes: ax.axhspan(y0,y1,color='#F6F6F6',zorder=-10)
    if pi>0:
        for ax in axes: ax.axhline(y1,color='#D3D3D3',lw=.55,zorder=-5)

hk=dict(ha='center',va='center',fontsize=9.2,fontweight='bold',color='#111111')
for ax,t in zip(axes[:4],['Protein','Analysis',r'log$_2$FC','FDR']): ax.text(.5,header_y,t,**hk)
axr.text((xmin+xmax)/2,header_y,r'log$_2$ fold change with 95% CI',**hk)

# One uninterrupted dotted rule below every header.
rule_y=n+1.28
for ax in axes:
    lo,hi=ax.get_xlim(); ax.hlines(rule_y,lo,hi,color='#777777',ls=(0,(2,3)),lw=.75,zorder=8)

for i,(p,m,v,pi,mi) in enumerate(rec):
    y=ys[i]
    if mi==0:
        axp.text(.5,sum(ys[pi*5:(pi+1)*5])/5,p,rotation=90,rotation_mode='anchor',
                 ha='center',va='center',fontsize=9.1,fontweight='bold')
    axa.text(.06,y,labels[m],ha='left',va='center',fontsize=8.45,
             fontweight='bold' if mi==0 else 'normal')
    axf.text(.5,y,f"{v['fc']:.3f}",ha='center',va='center',fontsize=8.35)
    q=f"{v['fdr']:.2e}" if v['fdr']<.001 else f"{v['fdr']:.3f}".lstrip('0')
    axq.text(.5,y,q,ha='center',va='center',fontsize=8.35)
    sig=v['fdr']<.05; blue='#2B6FA3'
    axr.errorbar(v['fc'],y,xerr=[[v['fc']-v['lo']],[v['hi']-v['fc']]],fmt='s',
                 ms=4.6,mew=.9,mfc=blue if sig else 'white',mec=blue,
                 ecolor=blue,elinewidth=1,capsize=2.1,zorder=3)

axq.spines['right'].set_visible(True); axq.spines['right'].set_color('#BEBEBE'); axq.spines['right'].set_linewidth(.7)
# Stop the zero reference line below the header rule/title.
axr.vlines(0,bottom,n+.55,color='#8A8A8A',lw=.7,zorder=0)
axr.set_xlabel('Effect relative to Sporadic PD',fontsize=8.9,labelpad=4)
axr.set_xticks([-1,0,1]); axr.set_xticklabels(['−1','0','1'],fontsize=8.2)
axr.tick_params(axis='x',length=3,width=.65,pad=2)
axr.spines['bottom'].set_visible(True); axr.spines['bottom'].set_color('#555555'); axr.spines['bottom'].set_linewidth(.7)
fig.subplots_adjust(left=.035,right=.99,top=.985,bottom=.075)
fig.savefig(out,dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.035)
print(out)
