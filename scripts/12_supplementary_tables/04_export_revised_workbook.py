import csv,json,math,re,os
from pathlib import Path
import xlsxwriter
base=Path('work')/'outputs/project314_revision'
data=json.load(open(base/'revision_data.json'))
# Correct the inherited README wording. The current NMC DaT panel has eleven eligible assays.
for row in data['README']['rows']:
 if row[0]=='NA values': row[1]='NA or blank denotes unavailable or not applicable. GSEA pathway identifiers were unavailable in the archived output. Baseline longitudinal contrast FDR was outside the reported testing families.'
# Provide explicit interpretation of the independent eligibility criteria.
data['README']['rows'].insert(6,['Assay QC counts','Pass_missingness and Pass_detectability are marginal criterion counts. Pass_both counts their intersection. Tested identifies the actual locked testing family.'])
data['README']['rows'].insert(9,['Recruitment-site models','Site is a categorical fixed effect, with age and sex. All originally eligible assays are included. Original effect sizes and confidence intervals are shown with the site-adjusted estimates in S7.'])
data['README']['rows'].insert(11,['GBA1 genotypes','Exact consensus genotype counts are mutually exclusive. N409S carrier totals include compound and homozygous genotypes. Percentages use the corresponding group and fluid denominator.'])
data['README']['rows'].insert(13,['Availability','S12 tabulates available measurements by visit among baseline participants. Later visits use the archived nine-protein availability counts and are marked outside the four-year analysis.'])
data['README']['rows'].insert(16,['Clinical imaging sensitivity','The eleven additional DaT-SPECT results in S16 and S17 adjust for DaTscan age, sex and baseline LEDD. FDR correction is across eleven proteins separately in each analysis.'])
# Consistent comparison labels for the SAA table.
t=data['S8_SAA'];i=t['headers'].index('Contrast')
for row in t['rows']:
 row[i]=row[i].replace('SAA positive vs SAA negative','SAA-positive vs SAA-negative').replace('SAA positive vs negative','SAA-positive vs SAA-negative').replace(' SAA adjusted',' (SAA-adjusted)')
# Sort genotype categories in clinical order; retain all values.
t=data['S3_Genetic_Variants'];t['rows'].sort(key=lambda r:(['CSF','Plasma'].index(r[0]),['LRRK2-PD','NMC-LRRK2','GBA-PD'].index(r[1]),-r[4],r[3]))
# Preserve formatting conventions from the existing workbook, with readable headers and filters.
path=base/'PROJECT314_LRRK2_SUPPLEMENTARY_TABLES_REVISED_FINAL.xlsx'
stage=base/'project314_revision_export.tmp.xlsx'
w=xlsxwriter.Workbook(str(stage),{'constant_memory':True,'strings_to_formulas':False,'strings_to_urls':False})
w.set_properties({'title':'Project 314 – Supplementary Tables','subject':'Revised manuscript supplementary tables','comments':'Aggregate, locked statistical results and reviewer sensitivity analyses.'})
w.set_calc_mode('auto')
common={'font_name':'Arial','font_size':10,'valign':'vcenter','font_color':'#222222'}
formats={}
for parity,bg in [(0,'#FFFFFF'),(1,'#F2F6FB')]:
 for kind,num in [('txt',None),('int','0'),('float','0.000'),('p','0.00E+00'),('pct','0.0'),('wrap',None)]:
  opt=dict(common,bg_color=bg,align='left' if kind in ('txt','wrap') else 'right');
  if num:opt['num_format']=num
  if kind=='wrap':opt['text_wrap']=True
  formats[parity,kind]=w.add_format(opt)
header=w.add_format(dict(common,bold=True,bg_color='#DCE6F1',font_color='#1F1F1F',align='center',text_wrap=True,bottom=2,bottom_color='#4F81BD'))
section=w.add_format(dict(common,bold=True,font_color='#315F91',font_size=11))
sig=w.add_format({'bg_color':'#EAF4E3','font_color':'#274E13'})

def fmt_kind(h):
 h=h.lower()
 if re.search(r'(?:^|_)(?:raw_p|p|bh_fdr|fdr)$',h):return 'p'
 if re.search(r'percent|percentage',h):return 'pct'
 if re.search(r'^(n(?:_|$)|group_n$|participants$|observations$|initial_assays$|tested$|excluded$|pass_|fail_|disagree_|raw_p_lt|fdr_lt|shared_eligible_assays$|significant_|recruitment_site$|years_from_bl$)|(?:_count$|_df$|_rank$|_columns$|_observations$|_participants$|_repeats$|_folds$|^set_size$)',h):return 'int'
 if re.search(r'log2fc|ci_|ci95|beta|estimate|slope|nes|auc|precision|importance|partial_r|rho|pearson|spearman|followup|vif|prevalence|interaction|_lower|_upper|_se$|standard_error|difference_at',h):return 'float'
 return 'txt'
def width(h,vals):
 if h=='Definition':return 110 if name=='README' else 60
 if h=='Item':return 32
 if h in ('Variant_genotype','BMP'):return 24
 if re.search(r'Leading_edge|Pathway_name|Formula|Covariates|Exclusion_reason|Source',h,re.I):return 55
 if re.search(r'Contrast|Comparison',h,re.I):return 54
 if re.search(r'Population|Outcome|Model|Multiple_testing_family|Random_effects_structure|Scope',h,re.I):return 34
 if h=='OlinkID':return 13
 if re.search(r'(Protein|Assay)$',h,re.I):return 17
 return min(34,max(13,len(h)*0.63+3,max((len(str(v)) for v in vals if v is not None and isinstance(v,str)),default=0)+2))
def typ(s):
 if s=='':return None
 if s in ('TRUE','FALSE'):return s=='TRUE'
 try:
  x=float(s)
  if math.isfinite(x):return int(x) if x.is_integer() and abs(x)<1e12 else x
 except ValueError:pass
 return s

def write_table(ws,headers,rows,offset=0,large=False,apply_filter=True):
 sample=[] if large else rows[:250]; kinds=[fmt_kind(h) for h in headers]
 for c,h in enumerate(headers):ws.set_column(c,c,width(h,[r[c] for r in sample]),formats[0,kinds[c]])
 ws.set_row(offset,32);ws.write_row(offset,0,headers,header)
 last=offset
 for ri,row in enumerate(rows,offset+1):
  last=ri;parity=(ri-offset)%2
  if name=='README':
   ws.set_row(ri,31 if len(str(row[1]))>150 else 18)
  else:ws.set_row(ri,15)
  for c,v in enumerate(row):
   if v is None:continue
   if isinstance(v,bool):ws.write_boolean(ri,c,v,formats[parity,'txt'])
   elif isinstance(v,(int,float)):ws.write_number(ri,c,v,formats[parity,kinds[c] if kinds[c]!='txt' else ('int' if isinstance(v,int) else 'float')])
   else:ws.write_string(ri,c,str(v),formats[parity,'wrap' if name=='README' and c==1 else 'txt'])
 if apply_filter:ws.autofilter(offset,0,last,len(headers)-1)
 for c,h in enumerate(headers):
  if re.search(r'(?:^|_)BH_FDR$|_FDR$',h,re.I) and not re.search(r'family|significant',h,re.I):
   cell=xlsxwriter.utility.xl_rowcol_to_cell(offset+1,c);ws.conditional_format(offset+1,c,last,c,{'type':'formula','criteria':f'=AND(ISNUMBER({cell}),{cell}<0.05)','format':sig})
 return last
for name,t in data.items():
 ws=w.add_worksheet(name);ws.hide_gridlines(2);ws.set_tab_color('#7F8C8D' if name=='README' else '#5B9BD5');ws.set_landscape();ws.set_margins(.25,.25,.25,.25);ws.set_default_row(15);ws.set_zoom(90);ws.repeat_rows(0);ws.fit_to_pages(1,0)
 if name=='README':ws.freeze_panes(1,0)
 elif name=='S2_Assay_Eligibility':ws.freeze_panes(1,6)
 else:ws.freeze_panes(1,0)
 if name=='S2_Assay_Eligibility':
  with open(base/'eligibility.csv',newline='') as f:
   reader=csv.reader(f);h=next(reader);n=write_table(ws,h,([typ(v) for v in row] for row in reader),large=True);assert n==173312
 elif name=='S22_CrossFluid_Effects':
  a=t['summary'];n=write_table(ws,a['headers'],a['rows'],apply_filter=False);ws.write(n+2,0,'Assay-level matched effects',section);b=t['detail'];write_table(ws,b['headers'],b['rows'],offset=n+3)
 else:write_table(ws,t['headers'],t['rows'],apply_filter=name!='README')
 print(name,flush=True)
w.close();os.replace(stage,path);print(path,flush=True)
