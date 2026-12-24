#!/usr/bin/env Rscript
# Reviewer revision: aggregate source tables for the supplementary workbook.
# All protein values, cohorts and proteome-wide tested assay sets are locked.
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(readxl)
})

d <- "work"
root <- "work"
plasma_dir <- file.path(d, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3")
out <- file.path(d, "PROJECT314_REVIEWER_BMP_AND_SUPPLEMENT_TABLES")
if (dir.exists(out)) stop("Output folder already exists: ",out)
ids <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
flag <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE","T","1","YES","Y")
num <- function(x) suppressWarnings(as.numeric(x))
read_csv <- function(path,...) fread(path,na.strings=c("","NA","N/A"),...)
groups <- c("Healthy_Control","Sporadic_PD","LRRK2_Prodromal","LRRK2_PD","GBA_PD")
labels <- setNames(c("Healthy controls","Sporadic-PD","NMC-LRRK2","LRRK2-PD","GBA-PD"),groups)
files <- list(
  CSF=list(participants=file.path(d,"PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"),
           values=file.path(d,"PROJECT314_CSF_BASELINE_VALUES.parquet"),
           assays=file.path(d,"PROJECT314_CSF_BASELINE_ASSAYS.csv")),
  Plasma=list(participants=file.path(plasma_dir,"PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv"),
              values=file.path(plasma_dir,"PROJECT314_PLASMA_BASELINE_VALUES.parquet"),
              assays=file.path(plasma_dir,"PROJECT314_PLASMA_BASELINE_ASSAYS.csv"))
)
expected <- list(CSF=setNames(c(117,458,121,93,55),groups),
                 Plasma=setNames(c(74,362,122,54,44),groups))

# 1. Locked participant sets and curated baseline metadata.
curated <- as.data.table(read_excel(file.path(d,"PPMI_Curated_Data_Cut_Public_20260511.xlsx"),
  sheet="20260511",range=cell_cols(1:154),na=c("","NA")))
curated <- curated[EVENT_ID=="BL",.(PATNO=ids(PATNO),SITE=as.character(SITE),
  SAA=as.character(CSFSAA),DURATION=num(duration_yrs),LEDD=num(LEDD))]
stopifnot(!anyDuplicated(curated$PATNO))
cohorts <- lapply(names(files),function(fluid) {
  p <- read_csv(files[[fluid]]$participants)
  p <- p[flag(PRIMARY_SAMPLE_ELIGIBLE) & FINAL_GROUP %chin% groups,
    .(PATNO=ids(PATNO),GROUP=FINAL_GROUP,AGE=num(ANALYSIS_AGE),SEX=as.character(SEX),
      G2019S=flag(G2019S_ONLY_SENSITIVITY_FLAG),GBA_variant=as.character(CONSENSUS_GBA))]
  stopifnot(!anyDuplicated(p$PATNO),all(complete.cases(p[,.(PATNO,GROUP,AGE,SEX)])),
    all(as.integer(table(factor(p$GROUP,levels=groups)))==expected[[fluid]]))
  p <- merge(p,curated,by="PATNO",all.x=TRUE,sort=FALSE)
  stopifnot(!anyNA(p$SITE))
  p
})
names(cohorts) <- names(files)

# 3. Recruitment-site counts for five manuscript groups, separately by fluid.
site_counts <- lapply(names(cohorts),function(fluid) {
  p <- cohorts[[fluid]]
  x <- dcast(p[,.(N=.N),by=.(SITE,GROUP)],SITE~GROUP,value.var="N",fill=0L)
  x[, Total:=rowSums(.SD),.SDcols=groups]
  stopifnot(all(colSums(x[,..groups])==expected[[fluid]]))
  setcolorder(x,c("SITE",groups,"Total"))
  setnames(x,c("SITE",groups),c("Recruitment_site",unname(labels)))
  x
})
names(site_counts) <- names(cohorts)

# 4. GBA1 variant/genotype distribution, checked against the prior locked table.
gba <- rbindlist(lapply(names(cohorts),function(fluid) {
  z <- cohorts[[fluid]][GROUP=="GBA_PD"]
  stopifnot(!anyNA(z$GBA_variant),all(nzchar(z$GBA_variant)))
  a <- z[,.(N=.N),by=.(GBA_VARIANT=GBA_variant)]
  a[,`:=`(fluid=fluid,percent=100*N/nrow(z))]
  a
}))
gba_locked <- read_csv(file.path(d,"PROJECT314_COMPLETE_GBA_MATRIX_20260927/02_GBA_VARIANT_DISTRIBUTION.csv"))
gba_check <- merge(gba,gba_locked,by=c("fluid","GBA_VARIANT"),suffixes=c("_new","_locked"))
stopifnot(nrow(gba_check)==nrow(gba),nrow(gba_check)==nrow(gba_locked),
          all(gba_check$N_new==gba_check$N_locked))
setcolorder(gba,c("fluid","GBA_VARIANT","N","percent"))

# 5. Longitudinal availability in the locked longitudinal CSF source.
# The original nine proteins provide the existing QC-passed visit records.
long_values <- read_csv(file.path(d,"PROJECT314_TARGETED_LONGITUDINAL_CSF_20260921/PROJECT314_TARGETED_LONGITUDINAL_CSF_VALUES.csv"),
  select=c("PATNO","EVENT_ID","GROUP","YEARS_FROM_BL","Protein","NPX_LONGITUDINAL_PRIMARY"))
long_values[,PATNO:=ids(PATNO)]
long_values <- long_values[is.finite(NPX_LONGITUDINAL_PRIMARY) &
  GROUP %chin% c("LRRK2_PD","Sporadic_PD","LRRK2_Prodromal")]
stopifnot(all(long_values$PATNO %chin% cohorts$CSF$PATNO))
visits <- unique(long_values[,.(EVENT_ID,YEARS_FROM_BL)])
stopifnot(!anyDuplicated(visits$EVENT_ID))
visit_counts <- long_values[,.(N_participants=uniqueN(PATNO)),by=.(GROUP,EVENT_ID,YEARS_FROM_BL)]
visit_grid <- CJ(GROUP=c("LRRK2_PD","Sporadic_PD","LRRK2_Prodromal"),EVENT_ID=visits$EVENT_ID)
visit_grid <- merge(visit_grid,visits,by="EVENT_ID")
visit_counts <- merge(visit_grid,visit_counts,by=c("GROUP","EVENT_ID","YEARS_FROM_BL"),all.x=TRUE)
visit_counts[is.na(N_participants),N_participants:=0L]
visit_counts[,`:=`(Group=unname(labels[GROUP]),Definition="At least one valid NPX among the original nine longitudinal proteins")]
visit_counts[,GROUP:=NULL]
setorder(visit_counts,YEARS_FROM_BL,Group)

# 6. Per-assay detectability and tested/excluded status for baseline contrasts.
# Reconstruct coverage from locked NPX and ABOVE_LOD_PRIMARY, without repeating
# QC or fitting any proteome-wide statistical model. Actual tested sets come
# directly from locked result tables, including fixed-family sensitivities.
core <- c("LRRK2_PD_vs_Healthy_Control","LRRK2_PD_vs_Sporadic_PD",
          "LRRK2_Prodromal_vs_Healthy_Control","LRRK2_Prodromal_vs_LRRK2_PD",
          "G2019S_PD_vs_Healthy_Control","G2019S_PD_vs_Sporadic_PD")
csf_core <- read_csv(file.path(d,"PROJECT314_FINAL_5_CSF_CONTRASTS_CURATED_GENETIC_20260920_ALL_RESULTS.csv"))
csf_g2019_hc <- read_csv(file.path(d,"PROJECT314_G2019S_PD_VS_HEALTHY_CONTROL_CURATED_GENETIC_20260920/G2019S_PD_vs_Healthy_Control_ALL_RESULTS.csv"))
csf_sp_hc <- read_csv(file.path(d,"PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_20261017_v5/PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_ALL_RESULTS.csv"))
pl_primary <- read_csv(file.path(d,"PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922/PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv"))
pl_extended <- read_csv(file.path(d,"PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922/NEW_LIMMA_ALL_RESULTS.csv"))
gba_results <- read_csv(file.path(d,"PROJECT314_COMPLETE_GBA_MATRIX_20260927/04_ALL_SIX_CONTRAST_RESULTS.csv"))

make_spec <- function(fluid,contrast,g1,g0,tested,n1,n0,source,fixed=FALSE) {
  list(fluid=fluid,contrast=contrast,g1=g1,g0=g0,tested=unique(as.character(tested)),
       n1=as.integer(n1),n0=as.integer(n0),source=source,fixed=fixed)
}
from_locked <- function(tab,fluid,source) {
  lapply(unique(tab$contrast),function(ct) {
    z <- tab[contrast==ct]
    tested <- if("eligible" %in% names(z)) z[flag(eligible),OlinkID] else z$OlinkID
    stopifnot(uniqueN(z$group_1)==1L,uniqueN(z$group_0)==1L,
              uniqueN(z$N_group_1)==1L,uniqueN(z$N_group_0)==1L)
    make_spec(fluid,ct,z$group_1[1],z$group_0[1],tested,z$N_group_1[1],z$N_group_0[1],source)
  })
}
specs <- c(from_locked(csf_core[contrast %chin% core],"CSF","Locked final CSF contrasts"),
  from_locked(csf_g2019_hc,"CSF","Locked G2019S vs HC"),
  list(make_spec("CSF","Sporadic_PD_vs_Healthy_Control","Sporadic_PD","Healthy_Control",
    csf_sp_hc$OlinkID,458,117,"Locked sporadic-PD vs HC")),
  from_locked(pl_primary,"Plasma","Locked plasma primary"),
  from_locked(pl_extended[contrast %chin% core],"Plasma","Locked plasma extended"),
  from_locked(gba_results[fluid=="CSF"],"CSF","Locked GBA matrix"),
  from_locked(gba_results[fluid=="Plasma"],"Plasma","Locked GBA matrix"))

# Additional existing proteome-wide SAA models and duration/LEDD sensitivities.
saa_dir <- file.path(d,"PROJECT314_FINAL_LRRK2_SAA_ANALYSES_20260921")
csf_saa <- read_csv(file.path(saa_dir,"PROJECT314_LRRK2_VS_SPORADIC_SAA_ADJUSTED_ALL_RESULTS.csv"))
csf_within <- read_csv(file.path(saa_dir,"PROJECT314_LRRK2_SAA_POSITIVE_VS_NEGATIVE_ALL_RESULTS.csv"))
specs <- c(specs,list(
  make_spec("CSF","LRRK2_PD_vs_Sporadic_PD_SAA_adjusted","LRRK2_PD_binary_SAA","Sporadic_PD_binary_SAA",
    csf_saa$OlinkID,93,448,"Locked M0 family in binary-SAA subset",TRUE),
  make_spec("CSF","LRRK2_PD_SAA_positive_vs_negative","LRRK2_PD_SAA_positive","LRRK2_PD_SAA_negative",
    csf_within$OlinkID,60,33,"Locked within-LRRK2 SAA")))
clinical_dir <- file.path(d,"PROJECT314_FINAL_LRRK2_CLINICAL_ADJUSTMENT_20260921")
for (term in c("M1_DURATION","M2_DURATION_LEDD")) {
  z <- read_csv(file.path(clinical_dir,paste0("PROJECT314_LRRK2_PD_vs_SPORADIC_PD_",term,"_ALL_RESULTS.csv")))
  specs <- c(specs,list(make_spec("CSF",paste0("LRRK2_PD_vs_Sporadic_PD_",term),
    "LRRK2_PD","Sporadic_PD",z$OlinkID,z$N_group_1[1],z$N_group_0[1],"Locked M0 assay family",TRUE)))
}
for (ct in c("LRRK2_PD_vs_Sporadic_PD_M1_duration","LRRK2_PD_vs_Sporadic_PD_M2_duration_LEDD",
             "LRRK2_PD_vs_Sporadic_PD_SAA_adjusted","LRRK2_PD_SAA_positive_vs_negative")) {
  z <- pl_extended[contrast==ct]
  stopifnot(nrow(z)>0L)
  g1 <- z$group_1[1]; g0 <- z$group_0[1]
  if(grepl("SAA_adjusted$",ct)) {g1 <- "LRRK2_PD_binary_SAA"; g0 <- "Sporadic_PD_binary_SAA"}
  if(grepl("M[12]_",ct)) {g1 <- "LRRK2_PD_complete_clinical"; g0 <- "Sporadic_PD_complete_clinical"}
  specs <- c(specs,list(make_spec("Plasma",ct,g1,g0,z$OlinkID,z$N_group_1[1],z$N_group_0[1],"Locked plasma extended")))
}

# Include the already completed site and corrected SAA-exclusion analyses.
sens_dir <- file.path(d,"PROJECT314_CSF_SITE_AND_SAA_SENSITIVITY")
sens <- read_csv(file.path(sens_dir,"ALL_LOCKED_ASSAYS.csv"))
sens_audit <- read_csv(file.path(sens_dir,"ANALYSIS_AUDIT.csv"))
stopifnot(!any(sens$Analysis=="SAA_negative_HC_NMC"),
  all(c("Site_adjusted","SAA_LBD_positive_excluded_HC_NMC") %in% sens$Analysis))
for (i in seq_len(nrow(sens_audit))) {
  a <- sens_audit[i]
  z <- sens[Analysis==a$Analysis & Contrast==a$Contrast]
  g <- strsplit(a$Contrast,"_vs_",fixed=TRUE)[[1]]
  if(a$Analysis=="SAA_LBD_positive_excluded_HC_NMC") {
    g[g %chin% c("Healthy_Control","LRRK2_Prodromal")] <- paste0(g[g %chin% c("Healthy_Control","LRRK2_Prodromal")],"_LBD_positive_excluded")
  }
  specs <- c(specs,list(make_spec("CSF",paste(a$Contrast,a$Analysis,sep="__"),g[1],g[2],
    z$OlinkID,a$N_group1,a$N_group0,"Locked original assay family",TRUE)))
}

group_ids <- function(p,g) {
  if(g=="G2019S_PD") return(p[GROUP=="LRRK2_PD" & G2019S==TRUE,PATNO])
  if(g=="LRRK2_PD_SAA_positive") return(p[GROUP=="LRRK2_PD" & SAA=="1",PATNO])
  if(g=="LRRK2_PD_SAA_negative") return(p[GROUP=="LRRK2_PD" & SAA=="0",PATNO])
  if(endsWith(g,"_binary_SAA")) return(p[GROUP==sub("_binary_SAA$","",g) & SAA %chin% c("0","1"),PATNO])
  if(endsWith(g,"_complete_clinical")) return(p[GROUP==sub("_complete_clinical$","",g) & is.finite(DURATION) & is.finite(LEDD),PATNO])
  if(endsWith(g,"_LBD_positive_excluded")) return(p[GROUP==sub("_LBD_positive_excluded$","",g) & (is.na(SAA) | SAA!="1"),PATNO])
  p[GROUP==g,PATNO]
}

eligibility <- rbindlist(lapply(names(files),function(fluid) {
  p <- cohorts[[fluid]]
  meta <- read_csv(files[[fluid]]$assays,select=c("OlinkID","Assay","UniProt","Panel"))
  stopifnot(nrow(meta)==5416L,!anyDuplicated(meta$OlinkID))
  fs <- Filter(function(s) s$fluid==fluid,specs)
  v <- arrow::open_dataset(files[[fluid]]$values) |>
    dplyr::filter(PATNO %in% p$PATNO) |>
    dplyr::select(PATNO,OlinkID,NPX_PRIMARY,ABOVE_LOD_PRIMARY) |>
    dplyr::collect() |> as.data.table()
  v[,PATNO:=ids(PATNO)]
  stopifnot(!anyDuplicated(v,by=c("PATNO","OlinkID")))
  setkey(v,PATNO)
  requested_groups <- unique(unlist(lapply(fs,function(s)c(s$g1,s$g0))))
  coverage <- setNames(lapply(requested_groups,function(g) {
    selected <- group_ids(p,g)
    a <- v[J(selected),nomatch=0L,allow.cartesian=TRUE]
    t <- a[,.(N_nonmissing=sum(is.finite(NPX_PRIMARY)),
              N_above_LOD=sum(flag(ABOVE_LOD_PRIMARY))),by=OlinkID]
    t <- merge(meta[,.(OlinkID)],t,by="OlinkID",all.x=TRUE)
    t[is.na(N_nonmissing),`:=`(N_nonmissing=0L,N_above_LOD=0L)]
    t[, N_total:=length(selected)]
    t
  }),requested_groups)
  rbindlist(lapply(fs,function(s) {
    a <- copy(coverage[[s$g1]]); b <- copy(coverage[[s$g0]])
    stopifnot(all(a$N_total==s$n1),all(b$N_total==s$n0),all(s$tested %chin% meta$OlinkID))
    setnames(a,names(a)[-1],paste0(names(a)[-1],"_group1"))
    setnames(b,names(b)[-1],paste0(names(b)[-1],"_group0"))
    x <- merge(merge(meta,a,by="OlinkID"),b,by="OlinkID")
    x[,`:=`(Percent_nonmissing_group1=100*N_nonmissing_group1/N_total_group1,
      Percent_nonmissing_group0=100*N_nonmissing_group0/N_total_group0,
      Percent_above_LOD_group1=100*N_above_LOD_group1/N_total_group1,
      Percent_above_LOD_group0=100*N_above_LOD_group0/N_total_group0)]
    x[,`:=`(Pass_missingness=Percent_nonmissing_group1>=80 & Percent_nonmissing_group0>=80,
      Pass_detectability=pmax(Percent_above_LOD_group1,Percent_above_LOD_group0)>=50,
      Tested=OlinkID %chin% s$tested)]
    x[, Current_coverage_eligible:=Pass_missingness & Pass_detectability]
    x[, Exclusion_reason:=fcase(Tested,"Tested",
      s$fixed & Current_coverage_eligible,"Outside locked original assay family",
      !Pass_missingness & !Pass_detectability,"Missingness and detectability",
      !Pass_missingness,"Missingness (<80% in at least one group)",
      !Pass_detectability,"Detectability (<50% above LOD in both groups)",
      default="Not tested in locked output; verify eligibility discrepancy")]
    x[,`:=`(Biofluid=fluid,Contrast=s$contrast,Group1=s$g1,Group0=s$g0,
      Fixed_original_family=s$fixed,Source=s$source)]
    setcolorder(x,c("Biofluid","Contrast","Group1","Group0","OlinkID","Assay","UniProt","Panel"))
    x
  }))
}))
eligibility_summary <- eligibility[,.(N_assays=.N,N_tested=sum(Tested),
  N_excluded=sum(!Tested),N_fail_missingness=sum(!Pass_missingness),
  N_fail_detectability=sum(!Pass_detectability),
  N_current_coverage_eligible=sum(Current_coverage_eligible),
  N_disagree_with_current_rules=sum(Tested!=Current_coverage_eligible)),
  by=.(Biofluid,Contrast,Fixed_original_family)]
stopifnot(all(eligibility_summary$N_assays==5416L))

# 7. Save aggregate tables only, ready to import into the final supplement.
dir.create(out,recursive=TRUE)
fwrite(site_counts$CSF,file.path(out,"02_CSF_recruitment_site_counts.csv"))
fwrite(site_counts$Plasma,file.path(out,"03_Plasma_recruitment_site_counts.csv"))
fwrite(gba,file.path(out,"04_GBA1_variant_distribution.csv"))
fwrite(visit_counts,file.path(out,"05_Longitudinal_CSF_visit_counts.csv"))
fwrite(eligibility,file.path(out,"06_Assay_eligibility_all_contrasts.csv"))
fwrite(eligibility_summary,file.path(out,"07_Assay_eligibility_summary.csv"))
fwrite(sens,file.path(out,"08_CSF_site_and_SAA_sensitivity.csv"))
fwrite(sens_audit,file.path(out,"09_CSF_site_and_SAA_audit.csv"))
fwrite(read_csv(file.path(sens_dir,"SAA_EXCLUSION_COUNTS.csv")),file.path(out,"10_SAA_exclusion_counts.csv"))
fwrite(read_csv(file.path(root,"outputs/PROJECT314_CSF_YEAR4_11PROTEIN_SENSITIVITY_RESULTS.csv")),
  file.path(out,"11_Year4_CSF_sensitivity.csv"))
fwrite(read_csv(file.path(root,"outputs/PROJECT314_11PROTEIN_LEDD_SENSITIVITY/DAT_LEDD_comparison.csv")),
  file.path(out,"12_DaTscan_LEDD_sensitivity.csv"))
print(eligibility_summary)
cat("Completed:",out,"\n")
