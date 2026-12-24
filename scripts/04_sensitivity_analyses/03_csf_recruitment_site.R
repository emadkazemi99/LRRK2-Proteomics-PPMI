#!/usr/bin/env Rscript
# CSF recruitment-site sensitivity using locked baseline NPX and
# original contrast-specific eligible assay families. No QC or cohort rebuild.
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(readxl)
  library(limma)
})

d <- "work"
out <- file.path(d, "PROJECT314_CSF_SITE_AND_SAA_SENSITIVITY")
if (dir.exists(out)) stop("Output folder already exists: ", out)
participants_file <- file.path(d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv")
values_file <- file.path(d, "PROJECT314_CSF_BASELINE_VALUES.parquet")
curated_file <- file.path(d, "PPMI_Curated_Data_Cut_Public_20260511.xlsx")
locked_files <- c(
  LRRK2_PD_vs_Healthy_Control=file.path(d,
    "PROJECT314_LRRK2_PD_vs_Healthy_Control_CURATED_GENETIC_20260920_ALL_RESULTS.csv"),
  LRRK2_PD_vs_Sporadic_PD=file.path(d,
    "PROJECT314_LRRK2_PD_vs_Sporadic_PD_CURATED_GENETIC_20260920_ALL_RESULTS.csv"),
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
  Group1=c("LRRK2_PD","LRRK2_PD","LRRK2_Prodromal","LRRK2_Prodromal"),
  Group0=c("Healthy_Control","Sporadic_PD","Healthy_Control","LRRK2_PD")
)
expected <- c(Healthy_Control=117L,Sporadic_PD=458L,LRRK2_Prodromal=121L,LRRK2_PD=93L)
locked <- lapply(locked_files,fread,na.strings=c("","NA"))
eligible <- lapply(locked,function(x) x[as_yes(eligible),unique(OlinkID)])
stopifnot(identical(as.integer(lengths(eligible)),c(927L,926L,910L,929L)))

# Fetch only locked eligible assays, once, from the analysis-ready NPX file.
all_ids <- unique(unlist(eligible,use.names=FALSE))
raw_npx <- arrow::open_dataset(values_file,format="parquet") |>
  dplyr::filter(.data$OlinkID %in% all_ids,
                .data$PATNO %in% participants$PATNO) |>
  dplyr::select(PATNO,OlinkID,NPX_PRIMARY) |>
  dplyr::collect() |> as.data.table()
raw_npx[, PATNO:=norm_id(PATNO)]
stopifnot(!anyDuplicated(raw_npx[,.(PATNO,OlinkID)]))

fit_contrast <- function(cohort,ids,g1,g0,with_site=FALSE) {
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
  model[,SITE:=droplevels(factor(SITE))]
  design <- if (with_site) model.matrix(~ GROUP + AGE + SEX + SITE,data=model)
            else model.matrix(~ GROUP + AGE + SEX,data=model)
  if(qr(design)$rank!=ncol(design)) stop("Non-full-rank design: ",g1," vs ",g0)
  coef_name <- grep("^GROUP",colnames(design),value=TRUE)
  stopifnot(length(coef_name)==1L,
    all(design[model$GROUP==g1,coef_name]==1),
    all(design[model$GROUP==g0,coef_name]==0))
  # Missing NPX values can make individual site coefficients non-estimable.
  # The group coefficient is estimable if adding its column increases the
  # rank of the observed design by one, irrespective of nuisance aliases.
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

results <- list(); audits <- list()
for (i in seq_len(2L)) {
  sp <- specs[i]
  original <- locked[[sp$Contrast]][as_yes(eligible)]
  ids <- eligible[[sp$Contrast]]
  full <- participants[GROUP %in% c(sp$Group1,sp$Group0)]
  n <- full[, .N, by=GROUP]
  stopifnot(all(n$N[match(c(sp$Group1,sp$Group0),n$GROUP)]==
                  expected[c(sp$Group1,sp$Group0)]))

  # First reproduce the age- and sex-adjusted locked model exactly.
  base <- fit_contrast(full,ids,sp$Group1,sp$Group0)$result
  check <- merge(base[,.(OlinkID,log2FC,raw_P,BH_FDR)],
    original[,.(OlinkID,locked_log2FC=log2FC,locked_P=raw_P,
                 locked_FDR=BH_FDR)],by="OlinkID")
  if (nrow(check)!=length(ids) ||
      max(abs(check$log2FC-check$locked_log2FC))>1e-7 ||
      max(abs(check$raw_P-check$locked_P))>1e-7 ||
      max(abs(check$BH_FDR-check$locked_FDR))>1e-7)
    stop("Locked baseline result was not reproduced: ",sp$Contrast)

  for (mode in "Site_adjusted") {
    analysis_cohort <- copy(full)
    with_site <- TRUE
    fit <- fit_contrast(analysis_cohort,ids,sp$Group1,sp$Group0,with_site)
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
}
all_results <- rbindlist(results,fill=TRUE)
audit <- rbindlist(audits,fill=TRUE)
dir.create(out, recursive=TRUE)
fwrite(all_results,file.path(out,"ALL_LOCKED_ASSAYS.csv"))
fwrite(all_results[Assay %in% markers],file.path(out,"ELEVEN_PROTEINS.csv"))
fwrite(audit,file.path(out,"ANALYSIS_AUDIT.csv"))
print(audit)
cat("Done: ",out,"\n",sep="")
