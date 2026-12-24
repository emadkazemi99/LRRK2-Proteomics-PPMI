#!/usr/bin/env Rscript
# CSF: exclude only LBD-like SAA-positive HC and NMC-LRRK2 participants.
# Append the three SAA exclusion fits to the site-adjusted results.
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(readxl)
  library(limma)
})

d <- "work"
out <- file.path(d, "PROJECT314_CSF_SITE_AND_SAA_SENSITIVITY")
if (!dir.exists(out)) stop("Previous sensitivity output folder missing: ", out)
previous_results <- fread(file.path(out,"ALL_LOCKED_ASSAYS.csv"))
previous_audit <- fread(file.path(out,"ANALYSIS_AUDIT.csv"))
site_results <- previous_results[Analysis=="Site_adjusted"]
site_audit <- previous_audit[Analysis=="Site_adjusted"]
stopifnot(nrow(site_results)==1853L,nrow(site_audit)==2L)
participants_file <- file.path(d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv")
values_file <- file.path(d, "PROJECT314_CSF_BASELINE_VALUES.parquet")
curated_file <- file.path(d, "PPMI_Curated_Data_Cut_Public_20260511.xlsx")
locked_files <- c(
  LRRK2_PD_vs_Healthy_Control=file.path(d,
    "PROJECT314_LRRK2_PD_vs_Healthy_Control_CURATED_GENETIC_20260920_ALL_RESULTS.csv"),
  LRRK2_Prodromal_vs_Healthy_Control=file.path(d,
    "PROJECT314_LRRK2_Prodromal_vs_Healthy_Control_CURATED_GENETIC_20260920_ALL_RESULTS.csv"),
  LRRK2_Prodromal_vs_LRRK2_PD=file.path(d,
    "PROJECT314_LRRK2_Prodromal_vs_LRRK2_PD_CURATED_GENETIC_20260920_ALL_RESULTS.csv")
)
stopifnot(all(file.exists(c(participants_file,values_file,curated_file,locked_files))))
norm_id <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
as_yes <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE","T","1")

participants <- fread(participants_file,na.strings=c("","NA"))
participants[, PATNO:=norm_id(PATNO)]
participants <- participants[as_yes(PRIMARY_SAMPLE_ELIGIBLE),
  .(PATNO,GROUP=FINAL_GROUP,AGE=as.numeric(ANALYSIS_AGE),SEX=as.character(SEX))]
stopifnot(!anyDuplicated(participants$PATNO))
participants <- participants[GROUP %in% c("Healthy_Control","LRRK2_Prodromal","LRRK2_PD")]

# SITE and CSFSAA are from the same locked curated release used in the paper.
# Read columns through CSFSAA once; retain only the three needed fields.
curated <- as.data.table(readxl::read_excel(curated_file,sheet="20260511",
  range=readxl::cell_cols(1:154),na=c("","NA")))
stopifnot(all(c("PATNO","EVENT_ID","SITE","CSFSAA") %in% names(curated)))
curated <- curated[,.(PATNO=norm_id(PATNO),EVENT_ID=trimws(as.character(EVENT_ID)),
  SITE=trimws(as.character(SITE)),CSFSAA=trimws(as.character(CSFSAA)))]
curated <- curated[EVENT_ID=="BL",.(PATNO,SITE,CSFSAA)]
stopifnot(!anyDuplicated(curated$PATNO))
participants <- merge(participants,curated,by="PATNO",all.x=TRUE,sort=FALSE)
if (participants[,anyNA(.SD),.SDcols=c("AGE","SEX","SITE")])
  stop("Missing age, sex, or baseline site in the locked CSF cohort")

markers <- c("ITGB2","TLR3","GPNMB","GPX1","TMEM106A","PRL",
             "CHIT1","OLR1","DDC","IFI30","MMP12")
specs <- data.table(
  Contrast=names(locked_files),
  Group1=c("LRRK2_PD","LRRK2_Prodromal","LRRK2_Prodromal"),
  Group0=c("Healthy_Control","Healthy_Control","LRRK2_PD")
)
expected <- c(Healthy_Control=117L,LRRK2_Prodromal=121L,LRRK2_PD=93L)
expected_after <- c(Healthy_Control=104L,LRRK2_Prodromal=114L,LRRK2_PD=93L)
participants[, Exclude_SAA := GROUP %in% c("Healthy_Control","LRRK2_Prodromal") &
  !is.na(CSFSAA) & CSFSAA=="1"]
stopifnot(participants[GROUP=="Healthy_Control" & Exclude_SAA,.N]==13L,
          participants[GROUP=="LRRK2_Prodromal" & Exclude_SAA,.N]==7L)
locked <- lapply(locked_files,fread,na.strings=c("","NA"))
eligible <- lapply(locked,function(x) x[as_yes(eligible),unique(OlinkID)])
stopifnot(identical(as.integer(lengths(eligible)),c(927L,910L,929L)))

# Fetch only locked eligible assays, once, from the analysis-ready NPX file.
all_ids <- unique(unlist(eligible,use.names=FALSE))
raw_npx <- arrow::open_dataset(values_file,format="parquet") |>
  dplyr::filter(.data$OlinkID %in% all_ids,
                .data$PATNO %in% participants$PATNO) |>
  dplyr::select(PATNO,OlinkID,NPX_PRIMARY) |>
  dplyr::collect() |> as.data.table()
raw_npx[, PATNO:=norm_id(PATNO)]
stopifnot(!anyDuplicated(raw_npx[,.(PATNO,OlinkID)]))

fit_contrast <- function(cohort,ids,g1,g0) {
  stopifnot(!anyDuplicated(cohort$PATNO),all(cohort$GROUP %in% c(g1,g0)))
  z <- merge(cohort,raw_npx[OlinkID %in% ids],by="PATNO",all=FALSE,sort=FALSE)
  wide <- dcast(z,PATNO~OlinkID,value.var="NPX_PRIMARY")
  model <- merge(cohort,wide,by="PATNO",all.x=TRUE,sort=FALSE)
  if (nrow(model)!=nrow(cohort) || !all(ids %in% names(model)))
    stop("NPX matrix changed cohort or omitted an eligible assay")
  expr <- t(as.matrix(model[,..ids]))
  storage.mode(expr) <- "double"
  rownames(expr) <- ids
  colnames(expr) <- model$PATNO
  model[,GROUP:=factor(GROUP,levels=c(g0,g1))]
  model[,SEX:=droplevels(factor(SEX))]
  design <- model.matrix(~ GROUP + AGE + SEX,data=model)
  if(qr(design)$rank!=ncol(design)) stop("Non-full-rank design: ",g1," vs ",g0)
  coef_name <- grep("^GROUP",colnames(design),value=TRUE)
  stopifnot(length(coef_name)==1L,
    all(design[model$GROUP==g1,coef_name]==1),
    all(design[model$GROUP==g0,coef_name]==0))
  # Check the group coefficient and residual degrees of freedom for each assay.
  group_index <- match(coef_name,colnames(design))
  assay_audit <- rbindlist(lapply(seq_along(ids),function(j) {
    observed <- is.finite(expr[j,])
    X <- design[observed,,drop=FALSE]
    rank_full <- qr(X)$rank
    rank_nuisance <- qr(X[,-group_index,drop=FALSE])$rank
    data.table(OlinkID=ids[j],
      N_group1_observed=sum(observed & model$GROUP==g1),
      N_group0_observed=sum(observed & model$GROUP==g0),
      Assay_design_rank=rank_full,
      Assay_design_columns=ncol(X),
      Assay_residual_df=nrow(X)-rank_full,
      Group_estimable=rank_full==rank_nuisance+1L)
  }))
  invalid <- assay_audit[!Group_estimable | Assay_residual_df<=0L,OlinkID]
  if(length(invalid)) stop("Non-estimable group effect or insufficient residual df: ",
    paste(invalid,collapse=", "))
  lm_fit <- limma::lmFit(expr,design)
  assay_audit[, Nuisance_NA_coefficients:=rowSums(is.na(
    lm_fit$coefficients[match(OlinkID,rownames(lm_fit$coefficients)),
                        -group_index,drop=FALSE]))]
  if(anyNA(lm_fit$coefficients[,coef_name]))
    stop("limma returned a missing group coefficient")
  fit <- limma::eBayes(lm_fit,robust=TRUE)
  result <- as.data.table(limma::topTable(fit,coef=coef_name,number=Inf,
    sort.by="none",adjust.method="none",confint=TRUE),keep.rownames="OlinkID")
  ci <- grep("^CI\\.",names(result),value=TRUE)
  stopifnot(length(ci)==2L,nrow(result)==length(ids))
  setnames(result,c("logFC","P.Value",ci),
    c("log2FC","raw_P","CI95_lower","CI95_upper"))
  if (any(!is.finite(result$log2FC)) || any(!is.finite(result$raw_P)))
    stop("Non-estimable group effect in at least one assay")
  result[,BH_FDR:=p.adjust(raw_P,"BH")]
  list(result=result,design=design,assay_audit=assay_audit)
}

results <- list(); audits <- list(); saa_counts <- list()
for (i in seq_len(nrow(specs))) {
  sp <- specs[i]
  original <- locked[[sp$Contrast]][as_yes(eligible)]
  ids <- eligible[[sp$Contrast]]
  full <- participants[GROUP %in% c(sp$Group1,sp$Group0)]
  n <- full[, .N, by=GROUP]
  stopifnot(all(n$N[match(c(sp$Group1,sp$Group0),n$GROUP)]==
                  expected[c(sp$Group1,sp$Group0)]))

  # Compare directly with the verified locked primary estimates.
  mode <- "SAA_LBD_positive_excluded_HC_NMC"
  affected <- c("Healthy_Control","LRRK2_Prodromal")
  analysis_cohort <- full[Exclude_SAA == FALSE]
  retained <- analysis_cohort[, .N, by=GROUP]
  stopifnot(all(retained$N[match(c(sp$Group1,sp$Group0),retained$GROUP)]==
                  expected_after[c(sp$Group1,sp$Group0)]))
  status_counts <- full[GROUP %in% affected,
    .(N=.N,N_excluded=sum(Exclude_SAA),N_retained=sum(!Exclude_SAA)),
    by=.(GROUP,CSFSAA)][order(GROUP,CSFSAA)]
  status_counts[, Contrast:=sp$Contrast]
  saa_counts[[length(saa_counts)+1L]] <- status_counts
  fit <- fit_contrast(analysis_cohort,ids,sp$Group1,sp$Group0)
  x <- merge(original[,.(OlinkID,Assay,old_log2FC=log2FC,
    old_CI_low=CI95_lower,old_CI_high=CI95_upper,
    old_P=raw_P,old_FDR=BH_FDR)],
    fit$result[,.(OlinkID,new_log2FC=log2FC,
      new_CI_low=CI95_lower,new_CI_high=CI95_upper,
      new_P=raw_P,new_FDR=BH_FDR)],by="OlinkID")
  x <- merge(x,fit$assay_audit,by="OlinkID",sort=FALSE)
  x[,`:=`(Analysis=mode,Contrast=sp$Contrast)]
  results[[length(results)+1L]] <- x
  both <- analysis_cohort[,.(N_groups=uniqueN(GROUP)),by=SITE][N_groups==2L,SITE]
  audits[[length(audits)+1L]] <- data.table(
    Analysis=mode,Contrast=sp$Contrast,
    N_group1=analysis_cohort[GROUP==sp$Group1,.N],
    N_group0=analysis_cohort[GROUP==sp$Group0,.N],
    N_sites=uniqueN(analysis_cohort$SITE),
    N_sites_with_both_groups=length(both),
    N_group1_in_shared_sites=analysis_cohort[GROUP==sp$Group1 & SITE %in% both,.N],
    N_group0_in_shared_sites=analysis_cohort[GROUP==sp$Group0 & SITE %in% both,.N],
    Design_columns=ncol(fit$design),Design_rank=qr(fit$design)$rank,
    Eligible_assays=length(ids),
    Assays_with_aliased_nuisance=sum(x$Nuisance_NA_coefficients>0L),
    Old_FDR_significant=sum(x$old_FDR<.05),
    New_FDR_significant=sum(x$new_FDR<.05)
  )
  cat(mode," | ",sp$Contrast," complete\n",sep="")
}
corrected <- rbindlist(results,fill=TRUE)
corrected_audit <- rbindlist(audits,fill=TRUE)
stopifnot(nrow(corrected)==2766L,nrow(corrected_audit)==3L,
          !anyDuplicated(corrected[,.(Contrast,OlinkID)]))
all_results <- rbindlist(list(site_results,corrected),use.names=TRUE)
audit <- rbindlist(list(site_audit,corrected_audit),use.names=TRUE)
# Stage the combined output after all three SAA models are complete.
outputs <- list(
  ALL_LOCKED_ASSAYS.csv=all_results,
  ELEVEN_PROTEINS.csv=all_results[Assay %in% markers],
  ANALYSIS_AUDIT.csv=audit,
  SAA_EXCLUSION_COUNTS.csv=rbindlist(saa_counts,fill=TRUE)
)
for (filename in names(outputs)) {
  fwrite(outputs[[filename]],file.path(out,paste0(filename,".tmp")))
}
for (filename in names(outputs)) {
  if (!file.rename(file.path(out,paste0(filename,".tmp")),file.path(out,filename)))
    stop("Unable to replace output: ",filename)
}
print(corrected_audit)
print(corrected[Assay %in% markers,
  .(Contrast,Assay,old_log2FC,old_P,old_FDR,new_log2FC,new_P,new_FDR)])
cat("Corrected SAA results saved; site results retained: ",out,"\n",sep="")
