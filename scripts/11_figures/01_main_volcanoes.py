from pathlib import Path
import math, openpyxl
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

R=Path('work')
B=R/'outputs/project314_revision/PROJECT314_LRRK2_SUPPLEMENTARY_TABLES_REVISED_FINAL.xlsx'
O=R/'PROJECT314_FINAL_VOLCANO_FIGURES_20261021'
O.mkdir(parents=True, exist_ok=True)
C=['LRRK2-PD vs Healthy controls','LRRK2-PD vs Sporadic PD','NMC-LRRK2 vs Healthy controls','NMC-LRRK2 vs LRRK2-PD']
T=['LRRK2-PD vs\nHealthy controls','LRRK2-PD vs\nSporadic PD','NMC-LRRK2 vs\nHealthy controls','NMC-LRRK2 vs\nLRRK2-PD']
COL={'u':'#D55E00','d':'#0072B2','n':'#BDBDBD'}
M={
 ('S5_CSF_DA',C[0],'PRL'):(-5,2,'right'),('S5_CSF_DA',C[0],'MMP12'):(-5,-7,'right'),
 ('S5_CSF_DA',C[2],'F12'):(-5,8,'right'),('S5_CSF_DA',C[2],'DDC'):(-5,-9,'right'),
 ('S5_CSF_DA',C[3],'NECAB1'):(-6,8,'right'),('S5_CSF_DA',C[3],'NECAB2'):(6,-8,'left'),
 ('S6_Plasma_DA',C[2],'RBP2'):(6,6,'left'),('S6_Plasma_DA',C[2],'DDC'):(5,0,'left'),
 ('S6_Plasma_DA',C[2],'FABP6'):(7,10,'left'),('S6_Plasma_DA',C[2],'VSIG2'):(-7,-2,'right'),
 ('S6_Plasma_DA',C[2],'CNDP1'):(-7,11,'right'),('S6_Plasma_DA',C[2],'FABP1'):(6,-5,'left'),
 ('S6_Plasma_DA',C[2],'PDZK1'):(-7,-14,'right'),('S6_Plasma_DA',C[2],'CCL25'):(-7,-25,'right'),
 ('S6_Plasma_DA',C[3],'AOC3'):(7,10,'left'),('S6_Plasma_DA',C[3],'RAMP2'):(-7,2,'right'),
 ('S6_Plasma_DA',C[3],'GFRA3'):(7,-10,'left')}

def load(sheet):
 ws=openpyxl.load_workbook(B,read_only=True,data_only=True)[sheet]; it=ws.iter_rows(values_only=True); h={v:i for i,v in enumerate(next(it))}; a=[]
 for r in it:
  if r[h['Contrast']] in C:
   p=max(float(r[h['Raw_P']]),1e-300); a.append(dict(c=r[h['Contrast']],n=str(r[h['Assay']]),x=float(r[h['log2FC']]),p=p,q=float(r[h['BH_FDR']]),y=-math.log10(p)))
 return a

def labs(z,sheet,c):
 s=sorted((r for r in z if r['q']<.05),key=lambda r:(r['q'],r['p'])); k=s if len(s)<=8 else s[:8]
 force=['ITGB2','DDC']+(['PRL','MMP12'] if sheet=='S5_CSF_DA' and c==C[0] else [])
 for n in force:
  q=next((r for r in s if r['n'].upper()==n),None)
  if q and q not in k: k[-1]=q
 return list(dict.fromkeys(map(id,k))) and k

def draw(sheet,name):
 a=load(sheet); groups=[[r for r in a if r['c']==c] for c in C]; xl=math.ceil((max(abs(r['x']) for r in a)+.1)*10)/10
 plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],'font.size':9,'axes.linewidth':.8})
 f,axs=plt.subplots(2,2,figsize=(8.15,7.45),facecolor='white')
 for i,(ax,z,c,t) in enumerate(zip(axs.flat,groups,C,T)):
  ns=[r for r in z if r['q']>=.05]; dn=[r for r in z if r['q']<.05 and r['x']<0]; up=[r for r in z if r['q']<.05 and r['x']>0]
  for q,col,zo in ((ns,COL['n'],2),(dn,COL['d'],3),(up,COL['u'],3)): ax.scatter([r['x'] for r in q],[r['y'] for r in q],s=18,alpha=.75,c=col,edgecolors='none',zorder=zo)
  ax.axvline(0,color='#B8B8B8',lw=.75,ls=(0,(1.5,2.5)),zorder=1)
  for j,r in enumerate(labs(z,sheet,c)):
   m=M.get((sheet,c,r['n']))
   if m: dx,dy,ha=m
   else: right=r['x']<xl*.78; dx=5 if right else -5; dy=2 if j%2==0 else -1; ha='left' if right else 'right'
   ax.annotate(r['n'],(r['x'],r['y']),xytext=(dx,dy),textcoords='offset points',ha=ha,va='center',fontsize=8,annotation_clip=False,zorder=5)
  ym=max(r['y'] for r in z); ax.set_xlim(-xl,xl); ax.set_ylim(-.12,ym+max(.75,.08*ym))
  ax.set_title(t,fontsize=10.8,fontweight='bold',pad=7); ax.text(-.12,1.08,'ABCD'[i],transform=ax.transAxes,fontsize=12,fontweight='bold',ha='left',va='top')
  ax.set_xlabel(r'log$_2$ fold change',fontsize=9.4); ax.set_ylabel(r'$-\log_{10}(P)$',fontsize=9.4)
  ax.tick_params(direction='out',length=3,width=.75,labelsize=8.3,labelbottom=True,labelleft=True,pad=2)
  ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False); ax.grid(False)
 f.subplots_adjust(left=.09,right=.985,top=.93,bottom=.075,wspace=.20,hspace=.48)
 f.savefig(O/name,dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.035); plt.close(f)

draw('S5_CSF_DA','PROJECT314_MAIN_FIGURE_1_CSF_VOLCANO_REVISED.png')
draw('S6_Plasma_DA','PROJECT314_MAIN_FIGURE_5_PLASMA_VOLCANO_REVISED.png')
print('done')
