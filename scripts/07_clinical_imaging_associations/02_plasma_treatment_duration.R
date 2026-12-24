#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(arrow);library(dplyr);library(readxl);library(sandwich);library(lmtest)})
d <- 'work'; pdir <- file.path(d,'PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3')
out <- 'work/outputs/project314_revision/plasma_ledd_four.csv'
dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
ids <- function(x) sub('\\.0+$','',as.character(x))
p <- fread(file.path(pdir,'PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv'))[PRIMARY_SAMPLE_ELIGIBLE==TRUE & FINAL_GROUP=='LRRK2_PD',.(PATNO=ids(PATNO),ANALYSIS_AGE,SEX)]
stopifnot(nrow(p)==54L,!anyDuplicated(p$PATNO))
a <- fread(file.path(d,'PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922/PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv'))
print(names(a))
markers <- unique(a[Assay %chin% c('DDC','AOC3','PRL','AGER'),.(Protein=Assay,OlinkID)])
stopifnot(nrow(markers)==4L)
c <- as.data.table(read_excel(file.path(d,'PPMI_Curated_Data_Cut_Public_20260511.xlsx'),sheet='20260511',range=cell_cols('A:AW')))[EVENT_ID=='BL',.(PATNO=ids(PATNO),duration_yrs=as.numeric(duration_yrs),LEDD=as.numeric(LEDD))]
stopifnot(!anyDuplicated(c$PATNO))
p <- merge(p,c,by='PATNO',all.x=TRUE)
v <- open_dataset(file.path(pdir,'PROJECT314_PLASMA_BASELINE_VALUES.parquet')) |> filter(OlinkID %in% markers$OlinkID) |> select(PATNO,OlinkID,NPX_PRIMARY) |> collect() |> as.data.table()
v[,PATNO:=ids(PATNO)]
v <- merge(v,p,by='PATNO'); stopifnot(!anyDuplicated(v,by=c('PATNO','OlinkID')))
r <- rbindlist(lapply(seq_len(nrow(markers)),function(i){
 oid <- markers$OlinkID[i]; z <- v[OlinkID==oid & complete.cases(v)];z[,`:=`(LEDD_per_100mg=LEDD/100,SEX=factor(SEX))];fit <- lm(NPX_PRIMARY~LEDD_per_100mg+duration_yrs+ANALYSIS_AGE+SEX,data=z)
 stopifnot(fit$rank==ncol(model.matrix(fit)))
 se <- sqrt(diag(vcovHC(fit,type='HC3'))); b<-coef(fit); df<-df.residual(fit); crit<-qt(.975,df)
 data.table(Protein=markers$Protein[i],OlinkID=oid,N=nrow(z),Outcome_term=c('LEDD_per_100mg','Disease_duration_years'),Beta=b[c('LEDD_per_100mg','duration_yrs')],CI_low=(b-crit*se)[c('LEDD_per_100mg','duration_yrs')],CI_high=(b+crit*se)[c('LEDD_per_100mg','duration_yrs')],Raw_P=(2*pt(-abs(b/se),df))[c('LEDD_per_100mg','duration_yrs')],HC3_standard_error=se[c('LEDD_per_100mg','duration_yrs')])
}))
r[,BH_FDR:=p.adjust(Raw_P,'BH'),by=Outcome_term]
old<-fread(file.path(d,'PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922/TARGETED_LEDD_DDC_PRL_HC3.csv'))
chk<-merge(r[Outcome_term=='LEDD_per_100mg'],old,by='Protein');stopifnot(all(abs(chk$Beta-chk$LEDD_beta_per_100mg)<1e-8),all(abs(chk$Raw_P-chk$LEDD_raw_P)<1e-8),all(chk$N.x==chk$N.y))
print(r);fwrite(r,out)
