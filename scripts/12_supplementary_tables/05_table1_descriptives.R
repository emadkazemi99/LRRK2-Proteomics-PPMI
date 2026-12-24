#!/usr/bin/env Rscript
# Baseline descriptive summaries, using the final group mapping and Table 1 definitions.
# Adapted from the original descriptive commands to cover both biofluids.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})
d <- "work"
groups <- c("Healthy_Control", "Sporadic_PD", "LRRK2_Prodromal", "LRRK2_PD", "GBA_PD")
labels <- setNames(c("Healthy controls", "Sporadic PD", "NMC-LRRK2", "LRRK2-PD", "GBA-PD"), groups)
files <- c(
  CSF = file.path(d, "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv"),
  Plasma = file.path(d, "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3", "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv")
)
ids <- function(x) sub("\\.0+$", "", trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(x))
flag <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
curated <- as.data.table(read_excel(file.path(d, "PPMI_Curated_Data_Cut_Public_20260511.xlsx"), sheet="20260511"))
bl <- curated[EVENT_ID=="BL", .(PATNO=ids(PATNO), duration_yrs=num(duration_yrs),
  LEDD=num(LEDD), PDTRTMNT=num(PDTRTMNT), CSFSAA=num(CSFSAA))]
stopifnot(!anyDuplicated(bl$PATNO))

summaries <- rbindlist(lapply(names(files), function(fluid) {
  p <- fread(files[[fluid]])
  p <- p[flag(PRIMARY_SAMPLE_ELIGIBLE) & FINAL_GROUP %chin% groups,
         .(PATNO=ids(PATNO), Group=FINAL_GROUP, Age=num(ANALYSIS_AGE),
           Sex=as.character(SEX), G2019S=flag(G2019S_ONLY_SENSITIVITY_FLAG))]
  z <- merge(p, bl, by="PATNO", all.x=TRUE)
  stopifnot(!anyDuplicated(z$PATNO))
  z[, {
    manifest <- Group[1] %chin% c("LRRK2_PD", "Sporadic_PD", "GBA_PD")
    binary <- CSFSAA %in% c(0,1)
    n <- .N
    female <- sum(toupper(trimws(Sex)) %chin% c("F", "FEMALE"))
    untreated <- sum(PDTRTMNT==0 & LEDD==0, na.rm=TRUE)
    g2019s <- sum(G2019S, na.rm=TRUE)
    q <- function(x) if (manifest) as.numeric(quantile(x, c(.25,.5,.75), na.rm=TRUE)) else rep(NA_real_,3)
    dur <- q(duration_yrs)
    dose <- q(LEDD)
    .(Fluid=fluid, N=n, Age_mean=mean(Age,na.rm=TRUE), Age_SD=sd(Age,na.rm=TRUE),
      Female_n=female, Female_percent=100*female/n,
      Duration_Q1=dur[1], Duration_median=dur[2], Duration_Q3=dur[3],
      LEDD_Q1=dose[1], LEDD_median=dose[2], LEDD_Q3=dose[3],
      Untreated_n=untreated, Untreated_percent=100*untreated/n,
      SAA_positive_n=sum(CSFSAA==1,na.rm=TRUE), SAA_binary_N=sum(binary),
      SAA_positive_percent=100*sum(CSFSAA==1,na.rm=TRUE)/sum(binary),
      G2019S_n=if (Group[1] %chin% c("LRRK2_PD","LRRK2_Prodromal")) g2019s else NA_integer_)
  }, by=Group]
}))
summaries[, Group:=unname(labels[Group])]
out <- file.path(d,"outputs","TABLE1_baseline_descriptives.csv")
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE)
fwrite(summaries,out)
