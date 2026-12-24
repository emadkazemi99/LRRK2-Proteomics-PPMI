#!/usr/bin/env Rscript
# Same baseline BMP models as the locked 11-protein analysis, adding LEDD.
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(readxl)
})

d <- "work"
out <- file.path("work", "PROJECT314_BMP_CORRECTED_URINE_20261221")
if (dir.exists(out)) stop("Output folder already exists: ",out)
ids <- function(x) sub("\\.0+$","",trimws(as.character(x)))
flag <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE","T","1","YES","Y")
num <- function(x) suppressWarnings(as.numeric(x))
keys <- c("Population","Protein","OlinkID","BMP")
markers <- data.table(
  Protein=c("ITGB2","TLR3","GPNMB","GPX1","TMEM106A","PRL","CHIT1","OLR1","DDC","IFI30","MMP12"),
  OlinkID=c("OID45166","OID44327","OID44692","OID44693","OID44329","OID44871","OID45071","OID44826","OID44598","OID43832","OID43980"))
bmp_names <- c("2,2' di-22:6-BMP","total di-22:6-BMP","total di-18:1-BMP")

# 1. Identical locked participants, baseline protein values and BMP records.
participants <- fread(file.path(d,"PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"))
carriers <- participants[flag(PRIMARY_SAMPLE_ELIGIBLE) &
  FINAL_GROUP %chin% c("LRRK2_PD","LRRK2_Prodromal"),
  .(PATNO=ids(PATNO),GROUP=FINAL_GROUP,AGE=num(ANALYSIS_AGE),SEX=as.character(SEX))]
stopifnot(!anyDuplicated(carriers$PATNO),all(complete.cases(carriers)),
  carriers[GROUP=="LRRK2_PD",.N]==93L,carriers[GROUP=="LRRK2_Prodromal",.N]==121L)

curated <- as.data.table(read_excel(file.path(d,"PPMI_Curated_Data_Cut_Public_20260511.xlsx"),
  sheet="20260511",range=cell_cols(1:154),na=c("","NA")))
clinical <- curated[EVENT_ID=="BL",.(PATNO=ids(PATNO),LEDD=num(LEDD),PDTRTMNT=num(PDTRTMNT))]
stopifnot(!anyDuplicated(clinical$PATNO))
carriers <- merge(carriers,clinical,by="PATNO",all.x=TRUE,sort=FALSE)
if(any(carriers$LEDD<0,na.rm=TRUE)) stop("Negative LEDD values detected")
carriers[, LEDD_per_100mg:=LEDD/100]

bmp_raw <- fread(file.path(d,"Current_Biospecimen_Analysis_Results_26Nov2026.csv"),
  select=c("PATNO","CLINICAL_EVENT","TYPE","TESTNAME","TESTVALUE","UNITS","PROJECTID"),
  na.strings=c("","NA","N/A"))
bmp_raw[,PATNO:=ids(PATNO)]
bmp <- bmp_raw[PATNO %chin% carriers$PATNO & CLINICAL_EVENT=="BL" & toupper(trimws(TYPE))=="URINE" &
  as.character(PROJECTID)=="145" & TESTNAME %chin% bmp_names,
  .(PATNO,BMP=TESTNAME,Value=num(TESTVALUE),Units=UNITS)]
stopifnot(all(bmp$Units=="ng/mg Creatinine"),!anyDuplicated(bmp[,.(PATNO,BMP)]))
stopifnot(uniqueN(bmp$PATNO)==191L, all(bmp[, .N, by=BMP]$N==191L))
print(merge(bmp,carriers,by="PATNO")[,.(N=uniqueN(PATNO)),by=.(GROUP,BMP)])
proteins <- arrow::open_dataset(file.path(d,"PROJECT314_CSF_BASELINE_VALUES.parquet")) |>
  dplyr::filter(OlinkID %in% markers$OlinkID,PATNO %in% carriers$PATNO) |>
  dplyr::select(PATNO,OlinkID,NPX_PRIMARY) |>
  dplyr::collect() |> as.data.table()
proteins[,PATNO:=ids(PATNO)]
stopifnot(!anyDuplicated(proteins[,.(PATNO,OlinkID)]),setequal(proteins$OlinkID,markers$OlinkID))
paired <- merge(merge(carriers,proteins,by="PATNO"),bmp,by="PATNO",allow.cartesian=TRUE)
paired <- paired[is.finite(NPX_PRIMARY) & is.finite(Value) & Value>0]
populations <- list(All_LRRK2_carriers=c("LRRK2_PD","LRRK2_Prodromal"),
                    LRRK2_PD="LRRK2_PD",NMC_LRRK2="LRRK2_Prodromal")

# 2. Same partial Spearman and linear regression functions as the prior BMP
# analysis. Preserve the original protein scaling and untransformed BMP outcome.
fit_pair <- function(a,covariates) {
  a <- copy(a)
  a[,`:=`(SEX=droplevels(factor(SEX)),GROUP=droplevels(factor(GROUP)))]
  X <- model.matrix(reformulate(covariates),data=a)
  rk <- qr(X)$rank
  if(nrow(a)<15L || rk!=ncol(X) || nrow(X)!=nrow(a))
    stop("Non-estimable covariate design or insufficient complete cases")
  rx <- lm.fit(X,rank(a$NPX_PRIMARY,ties.method="average"))$residuals
  ry <- lm.fit(X,rank(a$Value,ties.method="average"))$residuals
  rho <- cor(rx,ry)
  df <- nrow(a)-rk-1L
  stopifnot(is.finite(rho),abs(rho)<1,df>1)
  p <- 2*pt(-abs(rho*sqrt(df/(1-rho^2))),df=df)
  ci <- tanh(atanh(rho)+c(-1,1)*qnorm(.975)/sqrt(nrow(a)-rk-2L))
  fit <- lm(reformulate(c("PROTEIN_Z",covariates),response="Value"),data=a)
  stopifnot(fit$rank==ncol(model.matrix(fit)),nobs(fit)==nrow(a))
  co <- summary(fit)$coefficients["PROTEIN_Z",]
  ci_beta <- confint(fit,"PROTEIN_Z",level=.95)
  data.table(N=nrow(a),Partial_Spearman_rho=rho,
    Spearman_CI95_low=ci[1],Spearman_CI95_high=ci[2],Spearman_Raw_P=p,
    Linear_beta_per_SD=unname(co["Estimate"]),Linear_SE=unname(co["Std. Error"]),
    Linear_CI95_low=ci_beta[1],Linear_CI95_high=ci_beta[2],
    Linear_Raw_P=unname(co["Pr(>|t|)"]))
}

adjusted_rows <- list()
matched_rows <- list()
primary_rows <- list()
for(population in names(populations)) {
  groups <- populations[[population]]
  covariates <- c("AGE","SEX",if(population=="All_LRRK2_carriers") "GROUP")
  for(j in seq_len(nrow(markers))) {
    oid <- markers$OlinkID[j]
    protein_name <- markers$Protein[j]
    reference <- merge(carriers[GROUP %chin% groups,.(PATNO)],proteins[OlinkID==oid],by="PATNO")
    reference <- reference[is.finite(NPX_PRIMARY)]
    mu <- mean(reference$NPX_PRIMARY); sigma <- sd(reference$NPX_PRIMARY)
    stopifnot(is.finite(sigma),sigma>0)
    for(analyte in bmp_names) {
      a <- copy(paired[GROUP %chin% groups & OlinkID==oid & BMP==analyte])
      a[,PROTEIN_Z:=(NPX_PRIMARY-mu)/sigma]
      primary <- fit_pair(a,covariates)
      primary[,`:=`(Population=population,Protein=protein_name,OlinkID=oid,BMP=analyte,
        N_LRRK2_PD=sum(a$GROUP=="LRRK2_PD"),N_NMC_LRRK2=sum(a$GROUP=="LRRK2_Prodromal"),
        Covariates=paste(covariates,collapse=" + "))]
      primary_rows[[length(primary_rows)+1L]] <- primary
      # Same complete-case rule and matched comparison as the previous analysis.
      b <- a[is.finite(LEDD_per_100mg)]
      stopifnot(nrow(b)>=15L)
      matched <- fit_pair(b,covariates)
      varying_ledd <- uniqueN(b$LEDD_per_100mg)>1L
      if(population!="NMC_LRRK2" && !varying_ledd) stop("Unexpected constant LEDD: ",population)
      # A constant LEDD adds no estimable information. Keep the equivalent
      # age/sex model in NMC and explicitly label why LEDD cannot be included.
      adjusted <- if(varying_ledd) fit_pair(b,c(covariates,"LEDD_per_100mg")) else copy(matched)
      matched[,`:=`(Population=population,Protein=protein_name,OlinkID=oid,BMP=analyte)]
      adjusted[,`:=`(Population=population,Protein=protein_name,OlinkID=oid,BMP=analyte,
        N_LRRK2_PD=sum(b$GROUP=="LRRK2_PD"),N_NMC_LRRK2=sum(b$GROUP=="LRRK2_Prodromal"),
        N_missing_LEDD=nrow(a)-nrow(b),N_LEDD_positive=sum(b$LEDD>0),
        LEDD_included=varying_ledd,
        Model_note=if(varying_ledd) "LEDD adjusted" else if(all(b$LEDD==0)) "LEDD constant zero; age/sex model" else "LEDD constant; age/sex model",
        Covariates=paste(c(covariates,if(varying_ledd) "LEDD_per_100mg"),collapse=" + "))]
      matched_rows[[length(matched_rows)+1L]] <- matched
      adjusted_rows[[length(adjusted_rows)+1L]] <- adjusted
    }
  }
}

primary <- rbindlist(primary_rows)
matched <- rbindlist(matched_rows)
adjusted <- rbindlist(adjusted_rows)
for(tab in list(primary,matched,adjusted)) {
  stopifnot(nrow(tab)==99L,all(tab[, .N, by=.(Population,BMP)]$N==11L),
            !anyDuplicated(tab[,..keys]))
  tab[,`:=`(Spearman_BH_FDR=p.adjust(Spearman_Raw_P,"BH"),
            Linear_BH_FDR=p.adjust(Linear_Raw_P,"BH")),by=.(Population,BMP)]
}

# Locked primary result, matched-sample primary result, LEDD sensitivity.
prefix <- function(x,label) {
  y <- copy(x)
  cols <- setdiff(names(y),keys)
  setnames(y,cols,paste0(label,cols))
  y
}
comparison <- merge(merge(prefix(primary,"Original_"),prefix(matched,"Matched_"),by=keys),
                    prefix(adjusted,"LEDD_"),by=keys)
stopifnot(nrow(comparison)==99L)
setorder(comparison,Population,BMP,Protein)
audit <- carriers[,.(N=.N,N_LEDD_available=sum(is.finite(LEDD)),
  N_LEDD_missing=sum(!is.finite(LEDD)),N_LEDD_zero=sum(LEDD==0,na.rm=TRUE),
  N_LEDD_positive=sum(LEDD>0,na.rm=TRUE),N_PDTRTMNT_positive=sum(PDTRTMNT==1,na.rm=TRUE),
  N_untreated_strict=sum(PDTRTMNT==0 & LEDD==0,na.rm=TRUE)),by=GROUP]
summary <- comparison[,.(N_tests=.N,
  Original_Spearman_nominal=sum(Original_Spearman_Raw_P<.05),
  Original_Spearman_significant=sum(Original_Spearman_BH_FDR<.05),
  LEDD_Spearman_nominal=sum(LEDD_Spearman_Raw_P<.05),
  LEDD_Spearman_significant=sum(LEDD_Spearman_BH_FDR<.05),
  Original_Linear_nominal=sum(Original_Linear_Raw_P<.05),
  Original_Linear_significant=sum(Original_Linear_BH_FDR<.05),
  LEDD_Linear_nominal=sum(LEDD_Linear_Raw_P<.05),
  LEDD_Linear_significant=sum(LEDD_Linear_BH_FDR<.05)),by=.(Population,BMP)]

dir.create(out,recursive=TRUE)
fwrite(comparison,file.path(out,"BMP_LEDD_COMPARISON.csv"))
fwrite(primary,file.path(out,"BMP_PRIMARY_CORRECTED.csv"))
fwrite(audit,file.path(out,"BASELINE_LEDD_AUDIT.csv"))
fwrite(summary,file.path(out,"BMP_LEDD_SIGNIFICANCE_SUMMARY.csv"))
print(audit)
print(summary)
cat("Completed:",out,"\n")
