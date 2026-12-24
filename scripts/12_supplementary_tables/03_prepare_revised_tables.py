import csv,json,collections,math,re
from pathlib import Path
root=Path("work"); dl=Path('work'); rev=dl/'PROJECT314_REVIEWER_BMP_AND_SUPPLEMENT_TABLES'; out=root/'outputs/project314_revision'; out.mkdir(parents=True,exist_ok=True)
old=json.load(open(root/'outputs/project314_supplement/project314_supplement_data.json'))
def read(p):
 with open(p,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def typed(v):
 if v is None or v=='':return None
 if not isinstance(v,str):return v
 if v in ('TRUE','FALSE'):return v=='TRUE'
 try:
  n=float(v)
  if math.isfinite(n):return int(n) if n.is_integer() and abs(n)<1e12 else n
 except ValueError:pass
 return v

def label(v):
 if not isinstance(v,str):return v
 groups={'All_LRRK2_carriers':'All LRRK2 carriers','LRRK2_Prodromal':'NMC-LRRK2','G2019S_PD':'G2019S-LRRK2-PD','LRRK2_PD':'LRRK2-PD','Sporadic_PD':'Sporadic PD','Healthy_Control':'Healthy controls','GBA_PD':'GBA-PD','NMC_LRRK2':'NMC-LRRK2'}
 for k,val in groups.items():v=v.replace(k,val)
 return v.replace('_vs_',' vs ').replace('__Site_adjusted',' (site-adjusted)').replace('__SAA_LBD_positive_excluded_HC_NMC',' (SAA-positive excluded)').replace('_SAA_adjusted',' (SAA-adjusted)').replace('_SAA_positive vs negative',' SAA-positive vs SAA-negative').replace('_M1_DURATION',' (duration-adjusted)').replace('_M2_DURATION_LEDD',' (duration + LEDD-adjusted)').replace('_M1_duration',' (duration-adjusted)').replace('_M2_duration_LEDD',' (duration + LEDD-adjusted)')

def make(rows,headers=None):
 h=headers or list(rows[0]);return {'headers':h,'rows':[[typed(x.get(k)) for k in h] for x in rows]}
def unpack(t):return [dict(zip(t['headers'],r)) for r in t['rows']]
T=collections.OrderedDict(); orig=old['tables'];
# assay coverage registry including sensitivity sets
elig=read(rev/'06_Assay_eligibility_all_contrasts.csv'); assert len(elig)==173312
summary=collections.defaultdict(lambda:dict(Initial_assays=0,Pass_missingness=0,Pass_detectability=0,Pass_both=0,Tested=0,Excluded=0,Fail_missingness=0,Fail_detectability=0,Fixed_original_family=False,Disagree_with_current_rules=0))
for x in elig:
 k=(x['Biofluid'],label(x['Contrast'])); s=summary[k]; s['Initial_assays']+=1; s['N_Group_1']=int(x['N_total_group1']); s['N_Group_2']=int(x['N_total_group0'])
 m=x['Pass_missingness']=='TRUE';d=x['Pass_detectability']=='TRUE';t=x['Tested']=='TRUE';e=x['Current_coverage_eligible']=='TRUE';s['Pass_missingness']+=m;s['Pass_detectability']+=d;s['Pass_both']+=m and d;s['Tested']+=t;s['Excluded']+=not t;s['Fail_missingness']+=not m;s['Fail_detectability']+=not d;s['Disagree_with_current_rules']+=t!=e;s['Fixed_original_family']=x['Fixed_original_family']=='TRUE'
for s in summary.values():assert s['Initial_assays']==5416
# robust results with exact locked FDR families
csf=unpack(orig['S2_CSF_DA']);pl=unpack(orig['S3_Plasma_DA']);saa=unpack(orig['S5_SAA'])
def da(x,fluid,contrast):
 val=float(x['log2FC']); return dict(Fluid=fluid,Contrast=contrast,Group_1=label(x['group_1']),Group_2=label(x['group_0']),N_Group_1=typed(x['N_group_1']),N_Group_2=typed(x['N_group_0']),Assay=x['Assay'],OlinkID=x['OlinkID'],log2FC=val,CI_low=typed(x.get('CI95_low',x.get('CI95_lower'))),CI_high=typed(x.get('CI95_high',x.get('CI95_upper'))),Raw_P=typed(x['raw_P']),BH_FDR=typed(x['BH_FDR']),Eligible=True,Direction='Higher in Group_1' if val>0 else 'Lower in Group_1',FDR_significant=float(x['BH_FDR'])<.05)
plsrc=read(dl/'PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922/NEW_LIMMA_ALL_RESULTS.csv');pl_adjust=[da(x,'Plasma',label(x['contrast'])) for x in plsrc if '_M1_duration' in x['contrast'] or '_M2_duration_LEDD' in x['contrast']];assert len(pl_adjust)==4602
pl+=pl_adjust
raw_s=read(rev/'08_CSF_site_and_SAA_sensitivity.csv'); audits={ (x['Analysis'],x['Contrast']):x for x in read(rev/'09_CSF_site_and_SAA_audit.csv')}; sr=[];ex=[]
for x in raw_s:
 a=audits[x['Analysis'],x['Contrast']];g1,g0=x['Contrast'].split('_vs_');is_site=x['Analysis']=='Site_adjusted';c=label(x['Contrast'])+(' (site-adjusted)' if is_site else ' (SAA-positive excluded)');val=float(x['new_log2FC']); row=dict(Fluid='CSF',Contrast=c,Group_1=label(g1),Group_2=label(g0),N_Group_1=int(a['N_group1']),N_Group_2=int(a['N_group0']),Assay=x['Assay'],OlinkID=x['OlinkID'],log2FC=val,CI_low=typed(x['new_CI_low']),CI_high=typed(x['new_CI_high']),Raw_P=typed(x['new_P']),BH_FDR=typed(x['new_FDR']),Eligible=True,Direction='Higher in Group_1' if val>0 else 'Lower in Group_1',FDR_significant=float(x['new_FDR'])<.05,N_Group_1_observed=typed(x['N_group1_observed']),N_Group_2_observed=typed(x['N_group0_observed']),Original_log2FC=typed(x['old_log2FC']),Original_CI_low=typed(x['old_CI_low']),Original_CI_high=typed(x['old_CI_high']),Original_Raw_P=typed(x['old_P']),Original_BH_FDR=typed(x['old_FDR']));(sr if is_site else ex).append(row)
# S7 all adjusted proteome rows + targeted primary, G2019S and SAA rows from earlier table. Add full SAA/G2019S results via their existing main tabs.
csf_adjust=[]
for model,suffix in [('M1_DURATION',' (duration-adjusted)'),('M2_DURATION_LEDD',' (duration + LEDD-adjusted)')]:
 f=dl/'PROJECT314_FINAL_LRRK2_CLINICAL_ADJUSTMENT_20260921'/f'PROJECT314_LRRK2_PD_vs_SPORADIC_PD_{model}_ALL_RESULTS.csv';csf_adjust.extend(da(x,'CSF','LRRK2-PD vs Sporadic PD'+suffix) for x in read(f))
# Control matching counts, retaining actual assay-level FDR
all_da=csf+pl+saa+sr+ex+csf_adjust
# direct normalize equivalent labels for counting
norm=lambda s: re.sub(r'[^a-z0-9]','',s.lower()).replace('saaadjusted','saaadjusted').replace('saapositivevssaanegative','saapositivevsnegative')
ctr=collections.defaultdict(list)
for x in all_da: ctr[x['Fluid'],norm(x['Contrast'])].append(x)
rows=[]
for (fluid,c),s in summary.items():
 match=ctr.get((fluid,norm(c)),[])
 if not match:print('SUMMARY NO MATCH',fluid,c)
 else:assert len(match)==s['Tested'],(fluid,c,len(match),s['Tested'])
 rows.append(dict(Fluid=fluid,Contrast=c,**s,Raw_P_lt_0_05=sum(float(x['Raw_P'])<.05 for x in match) if match else None,FDR_lt_0_05=sum(float(x['BH_FDR'])<.05 for x in match) if match else None))
T['S1_Assay_QC']=make(rows)
# Full eligibility will be streamed to its own sheet. Preserve all source fields, use human-readable group/contrast names.
for x in elig:
 for k in ('Contrast','Group1','Group0'):x[k]=label(x[k])
with (out/'eligibility.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(elig[0]));w.writeheader();w.writerows(elig)
T['S2_Assay_Eligibility']=make(elig[:1]);del elig
# Exact variant counts across baseline cohorts
variants=[]
for fluid,p in [('CSF',dl/'PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv'),('Plasma',dl/'PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3/PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv')]:
 r=[x for x in read(p) if x['PRIMARY_SAMPLE_ELIGIBLE'].upper() in ('TRUE','1','T','YES','Y') and x['FINAL_GROUP'] in ('LRRK2_PD','LRRK2_Prodromal','GBA_PD')];cnt=collections.Counter((x['FINAL_GROUP'],x['CONSENSUS_GBA'] if x['FINAL_GROUP']=='GBA_PD' else x['CONSENSUS_LRRK2']) for x in r);tot=collections.Counter(x['FINAL_GROUP'] for x in r)
 for (g,v),n in sorted(cnt.items()):variants.append(dict(Fluid=fluid,Group=label(g),Gene='GBA1' if g=='GBA_PD' else 'LRRK2',Variant_genotype=v,N=n,Group_N=tot[g],Percent=100*n/tot[g]))
T['S3_Genetic_Variants']=make(variants)
site=[]
for fluid,f in [('CSF','02_CSF_recruitment_site_counts.csv'),('Plasma','03_Plasma_recruitment_site_counts.csv')]:
 site.extend(dict(Fluid=fluid,**x) for x in read(rev/f))
T['S4_Recruitment_Sites']=make(site)
T['S5_CSF_DA']=orig['S2_CSF_DA'];T['S6_Plasma_DA']=make(pl,orig['S3_Plasma_DA']['headers'])
rob=[]
for x in unpack(orig['S4_CSF_Robustness']):
 if x['Model'] in ('Disease-duration-adjusted','Disease-duration-plus-LEDD-adjusted'):continue
 rob.append(dict(Contrast=x['Contrast'],Protein=x['Protein'],OlinkID=x['OlinkID'],Model=x['Model'],N=x['N'],log2FC=x['log2FC'],CI_low=x['CI_low'],CI_high=x['CI_high'],Raw_P=x['Raw_P'],BH_FDR=x['BH_FDR'],FDR_significant=x['FDR_significant'],Scope='Prioritised 11 proteins'))
for x in csf_adjust+sr:
 rob.append(dict(Contrast=x['Contrast'],Protein=x['Assay'],OlinkID=x['OlinkID'],Model='Site-adjusted' if '(site-adjusted)' in x['Contrast'] else ('Disease-duration-plus-LEDD-adjusted' if 'LEDD' in x['Contrast'] else 'Disease-duration-adjusted'),N=x['N_Group_1']+x['N_Group_2'],log2FC=x['log2FC'],CI_low=x['CI_low'],CI_high=x['CI_high'],Raw_P=x['Raw_P'],BH_FDR=x['BH_FDR'],FDR_significant=x['FDR_significant'],Scope='All originally eligible assays',N_Group_1_observed=x.get('N_Group_1_observed'),N_Group_2_observed=x.get('N_Group_2_observed'),Original_log2FC=x.get('Original_log2FC'),Original_CI_low=x.get('Original_CI_low'),Original_CI_high=x.get('Original_CI_high'),Original_Raw_P=x.get('Original_Raw_P'),Original_BH_FDR=x.get('Original_BH_FDR')))
T['S7_CSF_Robustness']=make(rob,list(rob[-1]))
T['S8_SAA']=make(saa+ex,list(ex[0]));T['S9_NMC_DAT']=orig['S6_NMC_DAT'];T['S10_CSF_GSEA']=orig['S12_CSF_GSEA'];T['S11_Plasma_GSEA']=orig['S13_Plasma_GSEA']
# all visits, explicit model inclusion
vis=read(rev/'05_Longitudinal_CSF_visit_counts.csv'); finalvis=read(dl/'PROJECT314_11PROTEIN_LONGITUDINAL_0_TO_4_YEARS/VISIT_COUNTS.csv'); vm={(label(x['GROUP']),x['EVENT_ID']):x for x in finalvis};
for x in vis:
 x['Included_in_four_year_models']=int(x['YEARS_FROM_BL'])<=4
 if x['Included_in_four_year_models']:
  g=x['Group'].replace('Sporadic-PD','Sporadic PD');f=vm[g,x['EVENT_ID']];assert int(x['N_participants'])==int(f['N_participants']);x['Definition']='At least one valid NPX among 11 prioritised proteins';x['N_missing_LEDD']=f['N_missing_LEDD']
 else:x['N_missing_LEDD']=None
T['S12_Longitudinal_Visits']=make(vis)
long=read(dl/'PROJECT314_11PROTEIN_LONGITUDINAL_0_TO_4_YEARS/LONGITUDINAL_0_TO_4_YEARS_ALL_RESULTS.csv');assert len(long)==44
for x in long:
 for k in ['comparison','group_1','group_0']:x[k]=label(x[k])
 x['Model']={'Age_sex':'Age + sex','Age_sex_LEDD':'Age + sex + visit-specific LEDD'}[x['Model']]
T['S13_Longitudinal']=make(long);T['S14_Year4_Sensitivity']=make(read(rev/'11_Year4_CSF_sensitivity.csv'))
led=[dict(Fluid='CSF',**x) for x in unpack(orig['S8_LEDD_Duration'])]+[dict(Fluid='Plasma',**x) for x in read(out/'plasma_ledd_four.csv')];T['S15_LEDD_Duration']=make(led,list(led[0]))
dat=read(rev/'12_DaTscan_LEDD_sensitivity.csv'); sp=unpack(orig['S9_Partial_Spearman']);lr=unpack(orig['S10_Clinical_Regression']);
for x in sp:x['Model']='Primary'
for x in lr:x['Model']='Primary'
for x in dat:
 sp.append(dict(Outcome='MIAKAT bilateral putamen SBR',Protein=x['Protein'],OlinkID=x['OlinkID'],N=x['N'],Partial_r=x['rho'],CI_low=x['rho_low'],CI_high=x['rho_high'],Raw_P=x['rho_P'],BH_FDR=x['rho_FDR'],Covariates='DaTscan age + sex + baseline LEDD',Full_rank=True,Residual_df=int(x['N'])-5,Model='LEDD-adjusted'))
 lr.append(dict(Outcome='MIAKAT bilateral putamen SBR',Protein=x['Protein'],OlinkID=x['OlinkID'],N=x['N'],Beta_per_1SD_protein=x['beta'],CI_low=x['beta_low'],CI_high=x['beta_high'],Raw_P=x['beta_P'],BH_FDR=x['beta_FDR'],Covariates='Baseline protein Z + DaTscan age + sex + baseline LEDD',Full_rank=True,Model='LEDD-adjusted'))
T['S16_Partial_Spearman']=make(sp);T['S17_Clinical_Regression']=make(lr);T['S18_Clinical_Progression']=orig['S11_Clinical_Progression']
bmp=[]
for x in read(root/'PROJECT314_BMP_CORRECTED_URINE_20261221/BMP_LEDD_COMPARISON.csv'):
 for m in ('Original','LEDD'):
  y=dict(Population=label(x['Population']),Protein=x['Protein'],OlinkID=x['OlinkID'],BMP=x['BMP'],BMP_units='ng/mg creatinine',Model='Primary' if m=='Original' else 'LEDD-adjusted')
  y.update({k[len(m)+1:]:v for k,v in x.items() if k.startswith(m+'_') and k[len(m)+1:] not in ('Model_note','N_missing_LEDD','N_LEDD_positive','LEDD_included')});bmp.append(y)
assert len(bmp)==198;T['S19_BMP_Associations']=make(bmp)
T['S20_ML_Performance']=orig['S14_ML_Performance'];T['S21_ML_Stability']=orig['S15_ML_Stability'];T['S22_CrossFluid_Effects']=old['sections']['S16_CrossFluid_Effects'];T['S23_CrossFluid_Pathways']=orig['S17_CrossFluid_Pathways']
corr=[x for x in unpack(orig['S18_CrossFluid_Correlations']) if x['Analysis_population']=='Overall matched cohort']
for x in read(root/'PROJECT314_LRRK2_PD_CROSSFLUID_PARTIAL_CORRELATIONS_FINAL_11.csv'):
 corr.append(dict(Analysis_population='LRRK2-PD',Protein=x['Protein'],OlinkID=x['OlinkID'],N=x['Paired_N'],Partial_r=x['Partial_r'],CI_low=x['CI95_low'],CI_high=x['CI95_high'],Raw_P=x['Raw_P'],BH_FDR=x['BH_FDR'],Multiple_testing_family='11 prioritised CSF proteins'))
T['S24_CrossFluid_Correlations']=make(corr)
# Index, definitions, scope and units.
notes=[('Study title','CSF and Plasma Proteomic Profiling of LRRK2-Associated Parkinson’s Disease'),('Version','21 December 2026. Revised for peer review.'),('Effect direction','Positive log2FC indicates higher abundance in the first-listed group.'),('NPX','Normalised Protein eXpression on a log2 scale.'),('BH-FDR','Benjamini–Hochberg false-discovery rate. Numeric FDR < 0.05 is highlighted.'),('Eligibility','At least 80% nonmissing in both groups and at least 50% above LOD in one or both groups. Fixed-family models retain originally tested assays. Current coverage is reported separately.'),('SAA','Binary analyses use LBD-like positive versus negative. The three CSF exclusion analyses remove only 13 LBD-like positive HC and 7 LBD-like positive NMC-LRRK2 participants.'),('Longitudinal','Protein trajectories use baseline, year 3 and year 4. Baseline-only participants may contribute. Clinical progression uses its separate clinical follow-up.'),('Year-4 sensitivity','26 LRRK2-PD and 23 sporadic PD. All had baseline CSF. Covariates are visit age, sex, baseline disease duration + four years, and visit LEDD.'),('LEDD and duration','HC3 robust inference. BH correction across 11 CSF or four plasma proteins separately per term. Plasma coefficients were reproduced from locked baseline data.'),('BMP','191 carriers with urinary BMP available (79 LRRK2-PD, 112 NMC-LRRK2). Complete cases per protein. Three species, three populations, two covariate models. BH across 11 proteins separately for each species, population, model and method. Regression beta is ng/mg creatinine per SD protein.'),('Cross-fluid','Overall results use proteome-wide FDR. LRRK2-PD uses the final 11 prioritised CSF proteins, including IFI30 and MMP12.'),('NA values','NA or blank denotes unavailable or not applicable. GSEA pathway IDs were not saved. Baseline longitudinal contrast FDR was not part of the fitted testing families.'),('Software','R for statistical analyses and Python/scikit-learn for machine learning. Refer to the analysis scripts for session information.'),('ML','Repeat-level mean (SD) performance and stability. Individual OOF predictions are excluded from the workbook. Curves and ribbons require the saved repeat-specific OOF predictions.'),('Data sharing','Aggregate results only. Participant identifiers and raw NPX are excluded.')]
desc=['Contrast-specific assay counts and significance','All assay-level testing and exclusion status','Exact genetic consensus genotype distribution by group and fluid','Participant counts by site, group and fluid','All baseline CSF differential-abundance results','All baseline and duration/LEDD-adjusted plasma differential-abundance results','Primary and genetic/SAA targeted results plus full CSF duration, LEDD and site sensitivity results','SAA adjustment, within-LRRK2-PD SAA comparisons and SAA-positive exclusions','NMC-LRRK2 DaT deficit comparison','CSF pathway enrichment','Plasma pathway enrichment','Available longitudinal CSF samples by visit','Four-year trajectories with and without visit-specific LEDD','Year-4 cross-sectional sensitivity','Treatment and duration associations','Clinical and imaging partial Spearman models including LEDD-adjusted DaTscan','Clinical and imaging regression models including LEDD-adjusted DaTscan','Clinical and imaging progression','Urinary BMP partial Spearman and regression models with and without LEDD','Internal ML performance','ML feature stability','Matched participant effect concordance','Cross-fluid pathway concordance','Participant-level cross-fluid correlations']
T=collections.OrderedDict([('README',make([dict(Item=k,Definition=v) for k,v in notes+list(zip(T,desc))]))]+list(T.items()));assert len(T)==25
json.dump(T,open(out/'revision_data.json','w'),ensure_ascii=False,allow_nan=False)
print([(k,len(v.get('rows',[]))) for k,v in T.items()]);print('prepared')
