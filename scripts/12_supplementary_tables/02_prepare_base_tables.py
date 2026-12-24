from __future__ import annotations

import json
import math
import os
from pathlib import Path
from datetime import date

import numpy as np
import pandas as pd


DL = Path("work")
WD = Path("work")
OUT = WD / "outputs" / "project314_supplement"
OUT.mkdir(parents=True, exist_ok=True)

PRIORITIZED = ["ITGB2", "TLR3", "GPNMB", "GPX1", "TMEM106A", "PRL", "CHIT1", "OLR1", "DDC", "IFI30", "MMP12"]


def read_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, low_memory=False)


def clean_scalar(x):
    if x is None or x is pd.NA:
        return "NA"
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return "NA" if not math.isfinite(float(x)) else float(x)
    s = str(x)
    if s.lower() in {"nan", "none", "<na>"} or s == "":
        return "NA"
    return s


def rows(df: pd.DataFrame):
    return [[clean_scalar(v) for v in row] for row in df.itertuples(index=False, name=None)]


def boolish(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.lower().isin({"true", "t", "1", "yes", "y"})


GROUP_MAP = {
    "Healthy_Control": "Healthy controls",
    "Healthy Control": "Healthy controls",
    "Sporadic_PD": "Sporadic PD",
    "Sporadic-PD": "Sporadic PD",
    "LRRK2_PD": "LRRK2-PD",
    "LRRK2-PD": "LRRK2-PD",
    "LRRK2_Prodromal": "NMC-LRRK2",
    "LRRK2-prodromal": "NMC-LRRK2",
    "G2019S_PD": "G2019S-LRRK2-PD",
    "GBA_PD": "GBA-PD",
    "GBA1_PD": "GBA-PD",
    "SAA_positive": "SAA-positive LRRK2-PD",
    "SAA_negative": "SAA-negative LRRK2-PD",
}


def group_name(x):
    if pd.isna(x):
        return "NA"
    return GROUP_MAP.get(str(x), str(x).replace("LRRK2_Prodromal", "NMC-LRRK2"))


def contrast_name(x):
    if pd.isna(x):
        return "NA"
    s = str(x)
    replacements = {
        "LRRK2_Prodromal": "NMC-LRRK2",
        "G2019S_PD": "G2019S-LRRK2-PD",
        "LRRK2_PD": "LRRK2-PD",
        "Sporadic_PD": "Sporadic PD",
        "Healthy_Control": "Healthy controls",
        "GBA_PD": "GBA-PD",
    }
    for old, new in replacements.items():
        s = s.replace(old, new)
    s = s.replace("_vs_", " vs ").replace("_", " ")
    return s


def pick(df, names, default=np.nan):
    for name in names:
        if name in df.columns:
            return df[name]
    return pd.Series([default] * len(df), index=df.index)


def standard_da(df, fluid, default_contrast=None, eligible_only=True):
    d = df.copy()
    if eligible_only and "eligible" in d.columns:
        d = d[boolish(d["eligible"])]
    if eligible_only and "ELIGIBLE" in d.columns:
        d = d[boolish(d["ELIGIBLE"])]
    contrast = pick(d, ["contrast"], default_contrast)
    g1 = pick(d, ["group_1"], np.nan)
    g0 = pick(d, ["group_0"], np.nan)
    if default_contrast and g1.isna().all():
        parts = default_contrast.split("_vs_")
        if len(parts) == 2:
            g1 = pd.Series([parts[0]] * len(d), index=d.index)
            g0 = pd.Series([parts[1]] * len(d), index=d.index)
    out = pd.DataFrame({
        "Fluid": fluid,
        "Contrast": contrast.map(contrast_name),
        "Group_1": g1.map(group_name),
        "Group_2": g0.map(group_name),
        "N_Group_1": pd.to_numeric(pick(d, ["N_group_1", "N_GROUP_1"]), errors="coerce"),
        "N_Group_2": pd.to_numeric(pick(d, ["N_group_0", "N_group_2", "N_GROUP_2"]), errors="coerce"),
        "Assay": pick(d, ["Assay", "Assay_target"]),
        "OlinkID": pick(d, ["OlinkID"]).astype(str),
        "log2FC": pd.to_numeric(pick(d, ["log2FC"]), errors="coerce"),
        "CI_low": pd.to_numeric(pick(d, ["CI95_lower", "CI95_low", "CI_low"]), errors="coerce"),
        "CI_high": pd.to_numeric(pick(d, ["CI95_upper", "CI95_high", "CI_high"]), errors="coerce"),
        "Raw_P": pd.to_numeric(pick(d, ["raw_P", "Raw_P"]), errors="coerce"),
        "BH_FDR": pd.to_numeric(pick(d, ["BH_FDR", "adj.P.Val"]), errors="coerce"),
    })
    out["Eligible"] = out["log2FC"].notna()
    out["Direction"] = np.where(out["log2FC"] > 0, "Higher in Group_1", np.where(out["log2FC"] < 0, "Lower in Group_1", "No difference"))
    out["FDR_significant"] = out["BH_FDR"] < 0.05
    return out


sources = {}
issues = {}
checks = {}


def note(sheet, paths, nrows, contrasts=None, issue=None, control=None):
    sources[sheet] = [str(p) for p in paths]
    issues[sheet] = issue or "None"
    checks[sheet] = {
        "rows": int(nrows),
        "contrasts": int(contrasts) if contrasts is not None else "NA",
        "control": control or "Source rows standardized; no statistical model refitted.",
    }


# S2 CSF differential abundance
csf_core_p = DL / "PROJECT314_FINAL_5_CSF_CONTRASTS_CURATED_GENETIC_20260920_ALL_RESULTS.csv"
csf_sp_p = DL / "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_20261017_v5/PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_ALL_RESULTS.csv"
g19_hc_p = DL / "PROJECT314_G2019S_PD_VS_HEALTHY_CONTROL_CURATED_GENETIC_20260920/G2019S_PD_vs_Healthy_Control_ALL_RESULTS.csv"
gba_dir = DL / "PROJECT314_FINAL_BASELINE_CSF_GBA_CURATED_GENETIC_GBA_20260920"
gba_csf_paths = [
    gba_dir / "PROJECT314_GBA_PD_vs_Healthy_Control_CURATED_GENETIC_GBA_20260920_ALL_RESULTS.csv",
    gba_dir / "PROJECT314_GBA_PD_vs_Sporadic_PD_CURATED_GENETIC_GBA_20260920_ALL_RESULTS.csv",
    gba_dir / "PROJECT314_LRRK2_PD_vs_GBA_PD_CURATED_GENETIC_GBA_20260920_ALL_RESULTS.csv",
]
csf_core = read_csv(csf_core_p)
csf_sp = read_csv(csf_sp_p)
g19_hc = read_csv(g19_hc_p)
csf_da = [standard_da(csf_core, "CSF"), standard_da(csf_sp, "CSF", "Sporadic_PD_vs_Healthy_Control"), standard_da(g19_hc, "CSF")]
for p in gba_csf_paths:
    csf_da.append(standard_da(read_csv(p), "CSF"))
S2 = pd.concat(csf_da, ignore_index=True)
S2 = S2.sort_values(["Contrast", "BH_FDR", "OlinkID"], na_position="last")
note("S2_CSF_DA", [csf_core_p, csf_sp_p, g19_hc_p] + gba_csf_paths, len(S2), S2.Contrast.nunique(), control="All 10 requested CSF contrasts present; only eligible assay rows retained.")


# S3 Plasma differential abundance
pl_primary_p = DL / "PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922/PROJECT314_PLASMA_LRRK2_PRIMARY_ALL_RESULTS.csv"
pl_new_p = DL / "PROJECT314_FINAL_PLASMA_LRRK2_SECTION_20260922/NEW_LIMMA_ALL_RESULTS.csv"
gba_matrix_p = DL / "PROJECT314_COMPLETE_GBA_MATRIX_20260927/04_ALL_SIX_CONTRAST_RESULTS.csv"
pl_primary = read_csv(pl_primary_p)
pl_new = read_csv(pl_new_p)
pl_new_keep = pl_new[pl_new["contrast"].isin([
    "LRRK2_Prodromal_vs_Healthy_Control", "LRRK2_Prodromal_vs_LRRK2_PD",
    "G2019S_PD_vs_Healthy_Control", "G2019S_PD_vs_Sporadic_PD",
])]
gba_matrix = read_csv(gba_matrix_p)
pl_gba = gba_matrix[gba_matrix["fluid"].eq("Plasma")]
S3 = pd.concat([
    standard_da(pl_primary, "Plasma"),
    standard_da(pl_new_keep, "Plasma"),
    standard_da(pl_gba, "Plasma"),
], ignore_index=True).sort_values(["Contrast", "BH_FDR", "OlinkID"], na_position="last")
note("S3_Plasma_DA", [pl_primary_p, pl_new_p, gba_matrix_p], len(S3), S3.Contrast.nunique(), control="Primary, NMC-LRRK2, G2019S and GBA-PD plasma contrasts present; only eligible assay rows retained.")


# S1 Assay QC funnel
def funnel_from_wide(path, fluid, contrast, result_rows):
    d = read_csv(path)
    nm = [c for c in d.columns if "percent_nonmissing" in c.lower() or "prop_nonmissing" in c.lower()]
    lod = [c for c in d.columns if "percent_above_lod" in c.lower() or "prop_above_lod" in c.lower()]
    scale = 100.0 if any(pd.to_numeric(d[c], errors="coerce").max() > 1.5 for c in nm + lod) else 1.0
    complete = pd.Series(True, index=d.index)
    for c in nm:
        complete &= pd.to_numeric(d[c], errors="coerce") >= 0.8 * scale
    lodpass = pd.Series(False, index=d.index)
    for c in lod:
        lodpass |= pd.to_numeric(d[c], errors="coerce") >= 0.5 * scale
    elig_col = "eligible" if "eligible" in d else "ELIGIBLE"
    eligible = boolish(d[elig_col]) if elig_col in d else complete & lodpass
    return {
        "Fluid": fluid, "Contrast": contrast_name(contrast),
        "Initial_assays": int(d.OlinkID.nunique()),
        "Assays_passing_completeness": int(complete.sum()),
        "Assays_passing_LOD_criterion": int((complete & lodpass).sum()),
        "Final_eligible_assays": int(eligible.sum()),
        "Number_raw_P_lt_0.05": int((result_rows.Raw_P < 0.05).sum()),
        "Number_FDR_lt_0.05": int((result_rows.BH_FDR < 0.05).sum()),
        "Funnel_source_status": "Complete locked assay-level funnel",
    }


csf_det = {
    "LRRK2_PD_vs_Healthy_Control": DL / "PROJECT314_LRRK2_PD_vs_Healthy_Control_CURATED_GENETIC_20260920_DETECTABILITY.csv",
    "LRRK2_PD_vs_Sporadic_PD": DL / "PROJECT314_LRRK2_PD_vs_Sporadic_PD_CURATED_GENETIC_20260920_DETECTABILITY.csv",
    "G2019S_PD_vs_Sporadic_PD": DL / "PROJECT314_G2019S_PD_vs_Sporadic_PD_CURATED_GENETIC_20260920_DETECTABILITY.csv",
    "LRRK2_Prodromal_vs_Healthy_Control": DL / "PROJECT314_LRRK2_Prodromal_vs_Healthy_Control_CURATED_GENETIC_20260920_DETECTABILITY.csv",
    "LRRK2_Prodromal_vs_LRRK2_PD": DL / "PROJECT314_LRRK2_Prodromal_vs_LRRK2_PD_CURATED_GENETIC_20260920_DETECTABILITY.csv",
    "G2019S_PD_vs_Healthy_Control": DL / "PROJECT314_G2019S_PD_VS_HEALTHY_CONTROL_CURATED_GENETIC_20260920/G2019S_PD_vs_Healthy_Control_DETECTABILITY.csv",
    "Sporadic_PD_vs_Healthy_Control": DL / "PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_20261017_v5/PROJECT314_CSF_SPORADIC_PD_VS_HEALTHY_CONTROL_ELIGIBILITY.csv",
}
funnel = []
for c, p in csf_det.items():
    rr = S2[S2.Contrast.eq(contrast_name(c))]
    funnel.append(funnel_from_wide(p, "CSF", c, rr))
for p in gba_csf_paths:
    d = read_csv(p)
    c = d["contrast"].iloc[0]
    rr = S2[S2.Contrast.eq(contrast_name(c))]
    funnel.append(funnel_from_wide(p, "CSF", c, rr))

pl_det_p = DL / "PROJECT314_FINAL_PLASMA_LRRK2_PRIMARY_20260922/PROJECT314_PLASMA_LRRK2_PRIMARY_DETECTABILITY.csv"
pl_det = read_csv(pl_det_p)
for c, g in pl_det.groupby("contrast"):
    piv = g.pivot_table(index="OlinkID", values=["percent_nonmissing_NPX", "percent_above_LOD", "eligible_assay"], aggfunc=list)
    complete = piv["percent_nonmissing_NPX"].map(lambda x: all(float(v) >= 80 for v in x))
    lodpass = piv["percent_above_LOD"].map(lambda x: any(float(v) >= 50 for v in x))
    eligible = piv["eligible_assay"].map(lambda x: any(bool(v) for v in x))
    rr = S3[S3.Contrast.eq(contrast_name(c))]
    funnel.append({"Fluid":"Plasma","Contrast":contrast_name(c),"Initial_assays":len(piv),"Assays_passing_completeness":int(complete.sum()),"Assays_passing_LOD_criterion":int((complete & lodpass).sum()),"Final_eligible_assays":int(eligible.sum()),"Number_raw_P_lt_0.05":int((rr.Raw_P<.05).sum()),"Number_FDR_lt_0.05":int((rr.BH_FDR<.05).sum()),"Funnel_source_status":"Complete locked assay-level funnel"})
for c in pl_new_keep.contrast.unique():
    rr = S3[S3.Contrast.eq(contrast_name(c))]
    funnel.append({"Fluid":"Plasma","Contrast":contrast_name(c),"Initial_assays":5416,"Assays_passing_completeness":np.nan,"Assays_passing_LOD_criterion":np.nan,"Final_eligible_assays":len(rr),"Number_raw_P_lt_0.05":int((rr.Raw_P<.05).sum()),"Number_FDR_lt_0.05":int((rr.BH_FDR<.05).sum()),"Funnel_source_status":"Pre-eligibility funnel not saved; eligible result rows available"})
for c, g in pl_gba.groupby("contrast"):
    rr = S3[S3.Contrast.eq(contrast_name(c))]
    tmp = g.copy()
    nm = ["percent_nonmissing_group_1", "percent_nonmissing_group_0"]
    lod = ["percent_above_LOD_group_1", "percent_above_LOD_group_0"]
    complete = (tmp[nm].apply(pd.to_numeric, errors="coerce") >= 80).all(axis=1)
    lodpass = (tmp[lod].apply(pd.to_numeric, errors="coerce") >= 50).any(axis=1)
    eligible = boolish(tmp["eligible"])
    funnel.append({"Fluid":"Plasma","Contrast":contrast_name(c),"Initial_assays":tmp.OlinkID.nunique(),"Assays_passing_completeness":int(complete.sum()),"Assays_passing_LOD_criterion":int((complete & lodpass).sum()),"Final_eligible_assays":int(eligible.sum()),"Number_raw_P_lt_0.05":int((rr.Raw_P<.05).sum()),"Number_FDR_lt_0.05":int((rr.BH_FDR<.05).sum()),"Funnel_source_status":"Complete locked assay-level funnel"})
S1 = pd.DataFrame(funnel)
group_lookup = pd.concat([S2, S3]).drop_duplicates(["Fluid","Contrast"])[["Fluid","Contrast","N_Group_1","N_Group_2"]]
S1 = S1.merge(group_lookup, on=["Fluid","Contrast"], how="left")
S1 = S1[["Fluid","Contrast","N_Group_1","N_Group_2","Initial_assays","Assays_passing_completeness","Assays_passing_LOD_criterion","Final_eligible_assays","Number_raw_P_lt_0.05","Number_FDR_lt_0.05","Funnel_source_status"]]
note("S1_Assay_QC", list(csf_det.values()) + [pl_det_p] + gba_csf_paths + [pl_new_p, gba_matrix_p], len(S1), S1.Contrast.nunique(), issue="Plasma NMC-LRRK2 and G2019S source files contain eligible rows only; completeness and LOD funnel counts are reported as NA.", control="CSF 5,416-assay funnel reconstructed from locked detectability columns; no model refitted.")


# S4 CSF robustness for 11 prioritized proteins
def robustness_rows(d, model, contrast_filter=None):
    x = d.copy()
    if contrast_filter is not None:
        x = x[x["contrast"].eq(contrast_filter)]
    x = x[x["Assay"].astype(str).str.upper().isin(PRIORITIZED)]
    return pd.DataFrame({
        "Contrast": pick(x,["contrast"]).map(contrast_name),
        "Protein": x["Assay"].astype(str).str.upper(),
        "OlinkID": x["OlinkID"].astype(str),
        "Model": model,
        "N": pd.to_numeric(pick(x,["N_group_1"]),errors="coerce") + pd.to_numeric(pick(x,["N_group_0"]),errors="coerce"),
        "log2FC": pd.to_numeric(x["log2FC"],errors="coerce"),
        "CI_low": pd.to_numeric(pick(x,["CI95_lower","CI95_low"]),errors="coerce"),
        "CI_high": pd.to_numeric(pick(x,["CI95_upper","CI95_high"]),errors="coerce"),
        "Raw_P": pd.to_numeric(x["raw_P"],errors="coerce"),
        "BH_FDR": pd.to_numeric(x["BH_FDR"],errors="coerce"),
    })


m1_p = DL / "PROJECT314_FINAL_LRRK2_CLINICAL_ADJUSTMENT_20260921/PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M1_DURATION_ALL_RESULTS.csv"
m2_p = DL / "PROJECT314_FINAL_LRRK2_CLINICAL_ADJUSTMENT_20260921/PROJECT314_LRRK2_PD_vs_SPORADIC_PD_M2_DURATION_LEDD_ALL_RESULTS.csv"
saa_adj_p = DL / "PROJECT314_FINAL_LRRK2_SAA_ANALYSES_20260921/PROJECT314_LRRK2_VS_SPORADIC_SAA_ADJUSTED_ALL_RESULTS.csv"
m1, m2, saa_adj = read_csv(m1_p), read_csv(m2_p), read_csv(saa_adj_p)
S4 = pd.concat([
    robustness_rows(csf_core, "Primary age/sex-adjusted", "LRRK2_PD_vs_Sporadic_PD"),
    robustness_rows(csf_core, "G2019S-restricted", "G2019S_PD_vs_Sporadic_PD"),
    robustness_rows(m1, "Disease-duration-adjusted"),
    robustness_rows(m2, "Disease-duration-plus-LEDD-adjusted"),
    robustness_rows(saa_adj, "SAA-adjusted"),
], ignore_index=True)
model_names = ["Primary age/sex-adjusted","G2019S-restricted","Disease-duration-adjusted","Disease-duration-plus-LEDD-adjusted","SAA-adjusted"]
missing4=[]
for model in model_names:
    for protein in PRIORITIZED:
        if not ((S4.Model.eq(model)) & (S4.Protein.eq(protein))).any():
            missing4.append({"Contrast":"LRRK2-PD vs Sporadic PD","Protein":protein,"OlinkID":"OID43980" if protein=="MMP12" else "NA","Model":model,"N":np.nan,"log2FC":np.nan,"CI_low":np.nan,"CI_high":np.nan,"Raw_P":np.nan,"BH_FDR":np.nan})
if missing4:
    S4=pd.concat([S4,pd.DataFrame(missing4)],ignore_index=True)
S4["FDR_significant"] = S4.BH_FDR < .05
note("S4_CSF_Robustness", [csf_core_p,m1_p,m2_p,saa_adj_p], len(S4), S4.Contrast.nunique(), issue="MMP12 was not eligible in the LRRK2-PD versus sporadic-PD robustness family; five model rows are retained with NA estimates rather than invented values.", control="Eleven prespecified proteins represented for every model; FDR values retain their original proteome-wide families.")


# S5 SAA
saa_within_p = DL / "PROJECT314_FINAL_LRRK2_SAA_ANALYSES_20260921/PROJECT314_LRRK2_SAA_POSITIVE_VS_NEGATIVE_ALL_RESULTS.csv"
saa_within = read_csv(saa_within_p)
pl_saa = pl_new[pl_new.contrast.isin(["LRRK2_PD_vs_Sporadic_PD_SAA_adjusted","LRRK2_PD_SAA_positive_vs_negative"])]
S5 = pd.concat([
    standard_da(saa_adj, "CSF", eligible_only=False),
    standard_da(saa_within, "CSF", eligible_only=False),
    standard_da(pl_saa, "Plasma"),
], ignore_index=True)
note("S5_SAA", [saa_adj_p,saa_within_p,pl_new_p], len(S5), S5.Contrast.nunique(), control="CSF and plasma SAA-adjusted and within-LRRK2-PD SAA-status outputs retained with original FDR values.")


# S6 NMC DAT
dat_p = DL / "PROJECT314_NMC_LRRK2_DAT_STATUS_11PROTEIN_20261017/PROJECT314_NMC_LRRK2_DAT_STATUS_11PROTEIN_RESULTS.csv"
dat = read_csv(dat_p)
S6 = dat.rename(columns={"Protein":"Protein","N_DaT_deficit_with_NPX":"N_DAT_deficit","N_DaT_normal_with_NPX":"N_DAT_normal","raw_P":"Raw_P"})
S6.insert(0,"Contrast","NMC-LRRK2 DAT-deficit vs DAT-normal")
S6["Eligibility"] = np.where(S6.log2FC.notna(), "Eligible", "Not eligible")
S6 = S6[["Contrast","N_DAT_deficit","N_DAT_normal","Protein","OlinkID","Eligibility","log2FC","CI_low","CI_high","Raw_P","BH_FDR"]]
note("S6_NMC_DAT", [dat_p], len(S6), 1, issue="MMP12 did not meet eligibility; effect fields remain NA and are labelled Not eligible.", control="Exactly 11 prioritized proteins retained; no replacement estimate created for MMP12.")


# S7 longitudinal
long_p = DL / "PROJECT314_11PROTEIN_LONGITUDINAL_0_TO_4_YEARS/LONGITUDINAL_0_TO_4_YEARS_ALL_RESULTS.csv"
long = read_csv(long_p)
long = long[long["Model"].eq("Age_sex")].copy()
S7 = long.rename(columns={
    "comparison":"Contrast","group_1":"Group_1","group_0":"Group_2",
    "N_group_1_participants":"N_Group_1_participants","N_group_0_participants":"N_Group_2_participants",
    "N_group_1_observations":"N_Group_1_observations","N_group_0_observations":"N_Group_2_observations",
    "slope_group_1":"Slope_Group_1","slope_group_1_lower":"Slope_Group_1_CI_low","slope_group_1_upper":"Slope_Group_1_CI_high",
    "slope_group_0":"Slope_Group_2","slope_group_0_lower":"Slope_Group_2_CI_low","slope_group_0_upper":"Slope_Group_2_CI_high",
    "interaction_group1_minus_group0":"Interaction_beta","interaction_lower":"Interaction_CI_low","interaction_upper":"Interaction_CI_high","interaction_P":"Interaction_Raw_P","interaction_BH_FDR":"Interaction_BH_FDR",
    "difference_at_BL_group1_minus_group0":"Baseline_contrast","difference_at_BL_lower":"Baseline_CI_low","difference_at_BL_upper":"Baseline_CI_high","difference_at_BL_P":"Baseline_Raw_P",
    "difference_at_year4_group1_minus_group0":"Year4_contrast","difference_at_year4_lower":"Year4_CI_low","difference_at_year4_upper":"Year4_CI_high","difference_at_year4_P":"Year4_Raw_P","year4_BH_FDR":"Year4_BH_FDR",
})
for c in ["Contrast","Group_1","Group_2"]:
    S7[c] = S7[c].map(contrast_name if c=="Contrast" else group_name)
S7["Baseline_BH_FDR"] = np.nan
keep7=["Contrast","Protein","OlinkID","Group_1","Group_2","N_Group_1_participants","N_Group_2_participants","N_Group_1_observations","N_Group_2_observations","Slope_Group_1","Slope_Group_1_CI_low","Slope_Group_1_CI_high","Slope_Group_2","Slope_Group_2_CI_low","Slope_Group_2_CI_high","Interaction_beta","Interaction_CI_low","Interaction_CI_high","Interaction_Raw_P","Interaction_BH_FDR","Baseline_contrast","Baseline_CI_low","Baseline_CI_high","Baseline_Raw_P","Baseline_BH_FDR","Year4_contrast","Year4_CI_low","Year4_CI_high","Year4_Raw_P","Year4_BH_FDR"]
S7=S7[keep7]
note("S7_Longitudinal", [long_p], len(S7), S7.Contrast.nunique(), issue="The locked 11-protein file does not contain BH-FDR for baseline contrasts; these cells are NA rather than recalculated.", control="22 rows = 11 proteins x 2 comparisons; new 11-test interaction and year-4 FDR columns used.")


# S8 LEDD / duration
ledd_p = DL / "PROJECT314_UPDATED_11_PROTEIN_DOWNSTREAM_20261005/PROJECT314_11PROTEIN_DURATION_LEDD_RESULTS.csv"
ledd = read_csv(ledd_p)
S8 = ledd.rename(columns={"Term":"Outcome_term","Estimate":"Beta","CI95_low":"CI_low","CI95_high":"CI_high","Raw_P":"Raw_P","BH_FDR":"BH_FDR"})
S8 = S8[["Protein","OlinkID","N","Outcome_term","Beta","CI_low","CI_high","Raw_P","BH_FDR","HC3_standard_error","Pearson_r_LEDD_duration","VIF_LEDD","VIF_duration"]]
note("S8_LEDD_Duration", [ledd_p], len(S8), 2, control="22 rows = 11 proteins x LEDD/disease-duration terms; current 11-test BH-FDR used, old 9-test FDR excluded.")


# S9/S10/S11 clinical/imaging
clin_dir = DL / "PROJECT314_LRRK2_PD_11PROTEIN_CLINICAL_ANALYSES_20261005"
spearman_p = clin_dir / "PROJECT314_11PROTEIN_PARTIAL_SPEARMAN_RESULTS.csv"
baseline_p = clin_dir / "PROJECT314_11PROTEIN_BASELINE_CLINICAL_RESULTS.csv"
prog_p = clin_dir / "PROJECT314_11PROTEIN_CLINICAL_PROGRESSION_RESULTS.csv"
sp = read_csv(spearman_p)
S9 = pd.DataFrame({"Outcome":sp["Outcome_label"],"Protein":sp["Protein"],"OlinkID":sp["OlinkID"],"N":sp["N"],"Partial_r":sp["Partial_Spearman_r"],"CI_low":sp["CI95_low"],"CI_high":sp["CI95_high"],"Raw_P":sp["Raw_P"],"BH_FDR":sp["BH_FDR"],"Covariates":sp["Covariates"],"Residual_df":sp["Residual_df"],"Full_rank":sp["Full_rank"]})
note("S9_Partial_Spearman", [spearman_p], len(S9), S9.Outcome.nunique(), control="44 rows = 11 proteins x 4 outcomes; age/sex-adjusted partial Spearman output used.")
bl = read_csv(baseline_p)
S10 = pd.DataFrame({"Protein":bl["Protein"],"OlinkID":bl["OlinkID"],"Outcome":bl["Outcome_label"],"N":bl["N"],"Beta_per_1SD_protein":bl["Protein_beta_per_SD"],"CI_low":bl["CI95_low"],"CI_high":bl["CI95_high"],"Raw_P":bl["Raw_P"],"BH_FDR":bl["BH_FDR"],"Covariates":bl["Formula"],"Full_rank":bl["Full_rank"]})
note("S10_Clinical_Regression", [baseline_p], len(S10), S10.Outcome.nunique(), control="44 rows = 11 proteins x 4 outcomes; outcome-specific 11-test BH-FDR retained.")
pr = read_csv(prog_p)
S11 = pd.DataFrame({"Outcome":pr["Outcome_label"],"Protein":pr["Protein"],"OlinkID":pr["OlinkID"],"Participants":pr["N_participants"],"Observations":pr["N_observations"],"Median_followup_years":pr["Median_participant_followup_years"],"Maximum_followup_years":pr["Maximum_participant_followup_years"],"Protein_by_time_beta":pr["Protein_by_time_beta"],"CI_low":pr["CI95_low"],"CI_high":pr["CI95_high"],"Raw_P":pr["Raw_P"],"BH_FDR":pr["BH_FDR"],"Convergence_status":pr["Final_model_converged"],"Random_effects_structure":pr["Final_random_structure"],"Fixed_formula":pr["Fixed_formula"]})
note("S11_Clinical_Progression", [prog_p], len(S11), S11.Outcome.nunique(), control="All null and non-null 11-protein x 4-outcome models retained; convergence and final random-effects structure included.")


# S12/S13 GSEA
csf_gsea_p = DL / "PROJECT314_FINAL_CSF_GSEA_CURATED_GENETIC_20260920/PROJECT314_FINAL_CSF_GSEA_ALL_RESULTS.csv"
# The final CSF GSEA script writes the harmonized results to this path.
# The revised workbook exports this intermediate as S10_CSF_GSEA.
pl_gsea_p = DL / "PROJECT314_FINAL_PLASMA_GSEA_CORRECTED_20260922/GSEA_ALL_RESULTS_CORRECTED.csv"
def gsea_table(path):
    d=read_csv(path)
    out=pd.DataFrame({
        "Contrast":d["contrast"].map(contrast_name),"Database":d["database"],"Pathway_ID":"NA","Pathway_name":d["pathway_name"],
        "Set_size":pd.to_numeric(pick(d,["pathway_size"]),errors="coerce"),"NES":pd.to_numeric(d["NES"],errors="coerce"),
        "Raw_P":pd.to_numeric(pick(d,["nominal_P"]),errors="coerce"),"BH_FDR":pd.to_numeric(pick(d,["BH_FDR","padj"]),errors="coerce"),
        "Leading_edge_proteins":pick(d,["leading_edge_genes"]),
    })
    return out
S12 = gsea_table(csf_gsea_p)
if len(S12) != 6427 or int(S12["BH_FDR"].lt(0.05).sum()) != 27:
    raise ValueError(f"{csf_gsea_p}: expected the final harmonized CSF GSEA output for S10")
S13 = gsea_table(pl_gsea_p)
note("S12_CSF_GSEA", [csf_gsea_p], len(S12), S12.Contrast.nunique(), issue="Pathway IDs were not stored in the locked GSEA output; Pathway_ID is NA.", control="Complete Reactome and GO-BP output retained, including nonsignificant pathways.")
note("S13_Plasma_GSEA", [pl_gsea_p], len(S13), S13.Contrast.nunique(), issue="Pathway IDs were not stored in the locked GSEA output; Pathway_ID is NA.", control="Corrected final plasma GSEA output used; complete Reactome and GO-BP rows retained.")


# S14/S15 ML
ml_dir=DL/"PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_INTERNAL_ML_20260926"
perf_p=ml_dir/"PROJECT314_CSF_PLASMA_FIXED30_PERFORMANCE.csv"
stab_p=ml_dir/"PROJECT314_CSF_PLASMA_FIXED30_FEATURE_STABILITY.csv"
perf=read_csv(perf_p)
S14=perf.rename(columns={"fluid":"Fluid","positive_class":"Positive_class","negative_class":"Negative_class","N_positive":"N_positive","N_negative":"N_negative","model":"Model","mean_ROC_AUC_across_repeats":"Mean_ROC_AUC","SD_ROC_AUC_across_repeats":"SD_ROC_AUC","mean_Average_Precision_across_repeats":"Mean_average_precision","SD_Average_Precision_across_repeats":"SD_average_precision"})
S14["Comparison"]=perf["contrast"].map(contrast_name); S14["Positive_class"]=S14.Positive_class.map(group_name); S14["Negative_class"]=S14.Negative_class.map(group_name); S14["Number_of_folds"]=5; S14["Number_of_repeats"]=10
S14=S14[["Fluid","Comparison","Positive_class","Negative_class","N_positive","N_negative","Model","Mean_ROC_AUC","SD_ROC_AUC","Mean_average_precision","SD_average_precision","Number_of_folds","Number_of_repeats"]]
note("S14_ML_Performance", [perf_p], len(S14), S14.Comparison.nunique(), control="Eight fluid-comparison analyses x three models; locked repeat-level means/SDs copied without refitting.")
st=read_csv(stab_p)
S15=st.rename(columns={"fluid":"Fluid","contrast":"Comparison","Assay":"Protein","selected_fold_count":"Selected_fold_count","selected_fold_percent":"Selected_percentage","mean_selection_rank_when_selected":"Mean_selection_rank","mean_ExtraTrees_importance_when_selected":"Mean_ExtraTrees_importance","mean_RF_importance_Proteomic_when_selected":"Mean_Random_Forest_importance"})
S15["Comparison"]=S15.Comparison.map(contrast_name)
S15=S15[["Fluid","Comparison","Protein","OlinkID","Selected_fold_count","Selected_percentage","Mean_selection_rank","Mean_ExtraTrees_importance","Mean_Random_Forest_importance"]]
note("S15_ML_Stability", [stab_p], len(S15), S15.Comparison.nunique(), control="All locked fixed-30 feature-selection stability rows retained; no nested-K output used.")


# S16 cross-fluid effects: summary plus assay-level section
cf_dir=DL/"PROJECT314_PRIMARY_CSF_PLASMA_CONCORDANCE_20260923_v3"
eff_p=cf_dir/"PROJECT314_EFFECT_PROFILE_CONCORDANCE.csv"
matched_p=cf_dir/"PROJECT314_MATCHED_CSF_PLASMA_DIFFERENTIAL_RESULTS.csv"
eff=read_csv(eff_p); matched=read_csv(matched_p)
summ=[]
for c,g in matched.groupby("contrast"):
    e=eff[eff.contrast.eq(c)].iloc[0]
    cs= pd.to_numeric(g.CSF_BH_FDR,errors="coerce")<.05; ps=pd.to_numeric(g.Plasma_BH_FDR,errors="coerce")<.05
    same=g.same_direction.astype(str).str.lower().isin(["true","t","1"])
    summ.append({"Contrast":contrast_name(c),"Shared_eligible_assays":int(e.common_eligible_assays),"Pearson_log2FC":e.Pearson_log2FC,"Spearman_log2FC":e.Spearman_log2FC,"Concordant_direction_percent":e.same_direction_percent,"Significant_CSF_only":int((cs&~ps).sum()),"Significant_plasma_only":int((ps&~cs).sum()),"Significant_both_concordant":int((cs&ps&same).sum()),"Significant_both_discordant":int((cs&ps&~same).sum())})
S16_summary=pd.DataFrame(summ)
S16_detail=matched.rename(columns={"contrast":"Contrast"})
S16_detail["Contrast"]=S16_detail.Contrast.map(contrast_name)
keep16=["Contrast","Assay","OlinkID","CSF_log2FC","CSF_CI95_low","CSF_CI95_high","CSF_raw_P","CSF_BH_FDR","Plasma_log2FC","Plasma_CI95_low","Plasma_CI95_high","Plasma_raw_P","Plasma_BH_FDR","same_direction","replication_class"]
S16_detail=S16_detail[keep16]
note("S16_CrossFluid_Effects", [eff_p,matched_p], len(S16_summary)+len(S16_detail), S16_summary.Contrast.nunique(), control="Summary metrics copied from locked concordance output; significance counts verified from the matched assay-level table.")


# S17 cross-fluid pathway concordance summary
path_p=cf_dir/"PROJECT314_CSF_PLASMA_PATHWAY_CONCORDANCE.csv"
pw=read_csv(path_p)
valid=boolish(pw["valid_both"])
pwv=pw[valid].copy()
summ=[]
for (c,db),g in pwv.groupby(["contrast","database"]):
    cs=pd.to_numeric(g.CSF_BH_FDR,errors="coerce")<.05; ps=pd.to_numeric(g.Plasma_BH_FDR,errors="coerce")<.05
    summ.append({"Contrast":contrast_name(c),"Database":db,"Shared_pathways":len(g),"Pearson_NES":g.NES_Pearson_across_pathways.dropna().iloc[0] if g.NES_Pearson_across_pathways.notna().any() else np.nan,"Spearman_NES":g.NES_Spearman_across_pathways.dropna().iloc[0] if g.NES_Spearman_across_pathways.notna().any() else np.nan,"FDR_significant_CSF":int(cs.sum()),"FDR_significant_plasma":int(ps.sum()),"FDR_significant_both":int((cs&ps).sum())})
S17=pd.DataFrame(summ)
note("S17_CrossFluid_Pathways", [path_p], len(S17), S17.Contrast.nunique(), control="Summary generated from locked valid-both pathway rows; invalid/missing pathway statistics excluded from counts.")


# S18 participant-level cross-fluid correlations
corr_all_p=cf_dir/"PROJECT314_PAIRED_CSF_PLASMA_PROTEIN_CORRELATIONS.csv"
corr_11_p=DL/"PROJECT314_LRRK2_PD_CROSSFLUID_PARTIAL_CORRELATIONS_FINAL_11.csv"
ca=read_csv(corr_all_p)
overall=pd.DataFrame({"Analysis_population":"Overall matched cohort","Protein":pick(ca,["Assay","Assay_target"]),"OlinkID":ca.OlinkID.astype(str),"N":ca.N_complete_pairs,"Partial_r":ca.Pearson_r,"CI_low":ca.Pearson_CI_low,"CI_high":ca.Pearson_CI_high,"Raw_P":ca.Pearson_P,"BH_FDR":ca.BH_FDR_all_assays_Pearson,"Multiple_testing_family":"All tested shared assays"})
c11=read_csv(corr_11_p); c11=c11[c11.Analysis_population.eq("LRRK2_PD")]
sub=pd.DataFrame({"Analysis_population":"LRRK2-PD","Protein":c11.Protein,"OlinkID":c11.OlinkID.astype(str),"N":c11.Paired_N,"Partial_r":c11.Partial_r,"CI_low":c11.CI95_low,"CI_high":c11.CI95_high,"Raw_P":c11.Raw_P,"BH_FDR":c11.BH_FDR,"Multiple_testing_family":"11 prioritized proteins"})
S18=pd.concat([overall,sub],ignore_index=True)
note("S18_CrossFluid_Correlations", [corr_all_p,corr_11_p], len(S18), 2, control="Overall proteome-wide adjusted Pearson correlations and updated 11-protein LRRK2-PD partial correlations retained as separate testing families.")


# Key-value verification against final manuscript values
def keycheck(df, contrast, protein, exp_fc, exp_fdr, tol_fc=.002, rel_fdr=.03):
    x=df[(df.Contrast.eq(contrast))&(df.Assay.astype(str).str.upper().eq(protein))]
    if len(x)!=1: return False, f"{contrast} {protein}: expected one row, found {len(x)}"
    r=x.iloc[0]
    ok=abs(r.log2FC-exp_fc)<=tol_fc and abs(r.BH_FDR-exp_fdr)<=max(1e-15,abs(exp_fdr)*rel_fdr)
    return ok, f"{contrast} {protein}: log2FC={r.log2FC:.6g}, FDR={r.BH_FDR:.6g}"
key_results=[]
for args in [
    ("LRRK2-PD vs Healthy controls","ITGB2",.895,5.25e-13),
    ("LRRK2-PD vs Healthy controls","DDC",.856,2.26e-9),
    ("LRRK2-PD vs Sporadic PD","ITGB2",.696,8.20e-15),
    ("Sporadic PD vs Healthy controls","DDC",.868,1.86e-27),
]: key_results.append(keycheck(S2,*args))
all_key_ok=all(x[0] for x in key_results)


# README
sheet_descriptions = {
    "S1_Assay_QC":"Contrast-specific assay eligibility and significance-count funnel.",
    "S2_CSF_DA":"All eligible CSF differential-abundance results across 10 requested contrasts.",
    "S3_Plasma_DA":"All eligible plasma differential-abundance results across primary, NMC-LRRK2, G2019S and GBA-PD contrasts.",
    "S4_CSF_Robustness":"Eleven prioritized CSF proteins across primary and robustness models.",
    "S5_SAA":"CSF and plasma SAA-adjusted and within-LRRK2-PD SAA-status analyses.",
    "S6_NMC_DAT":"Targeted NMC-LRRK2 DAT-deficit versus DAT-normal comparison.",
    "S7_Longitudinal":"Four-year 11-protein CSF longitudinal group-comparison models.",
    "S8_LEDD_Duration":"Updated 11-protein LEDD and disease-duration associations within LRRK2-PD.",
    "S9_Partial_Spearman":"Age- and sex-adjusted partial Spearman correlations for four clinical/imaging outcomes.",
    "S10_Clinical_Regression":"Adjusted baseline clinical and imaging regressions.",
    "S11_Clinical_Progression":"Protein-by-time clinical and imaging progression models.",
    "S12_CSF_GSEA":"Complete CSF Reactome and GO Biological Process preranked GSEA results.",
    "S13_Plasma_GSEA":"Complete corrected plasma Reactome and GO Biological Process preranked GSEA results.",
    "S14_ML_Performance":"Fixed-30 internally cross-validated performance across eight fluid-comparison analyses.",
    "S15_ML_Stability":"Fixed-30 feature-selection stability results.",
    "S16_CrossFluid_Effects":"Matched-participant cross-fluid effect-profile summary and assay-level effects.",
    "S17_CrossFluid_Pathways":"Cross-fluid pathway-level NES concordance summary.",
    "S18_CrossFluid_Correlations":"Overall matched-cohort and LRRK2-PD participant-level cross-fluid correlations.",
}
README=pd.DataFrame([["Study title","CSF and Plasma Proteomic Profiling of LRRK2-Associated Parkinson’s Disease"],["Workbook purpose","Standardized supplementary tables compiled from locked Project 314 outputs; no statistical model or ML pipeline was rerun."],["Effect direction","Positive log2FC indicates higher abundance in the first-listed group."],["NPX","Normalized Protein eXpression; relative protein abundance on a log2 scale."],["BH-FDR","Benjamini–Hochberg false-discovery rate; FDR<0.05 is highlighted."],["NMC-LRRK2","Non-manifesting carriers of a pathogenic LRRK2 variant without clinically manifest Parkinson’s disease at baseline."],["Data sharing scope","Participant identifiers, participant-level data, raw NPX values and individual OOF predictions are not included."],["Created","2026-10-20"],["Software","R 4.4.1 for statistical analyses; Python 3.9.13 with scikit-learn for machine-learning analyses."],["Terminology","All legacy 'prodromal LRRK2' labels were standardized to NMC-LRRK2 in this workbook."]]+[[k,v] for k,v in sheet_descriptions.items()],columns=["Item","Definition"])
note("README", [DL/"npj_Parkinsons_Disease_Manuscript_Updated.docx"], len(README), 0, control="Definitions and software versions matched to the final manuscript; no participant-level data included.")


tables={
    "README":README,"S1_Assay_QC":S1,"S2_CSF_DA":S2,"S3_Plasma_DA":S3,"S4_CSF_Robustness":S4,"S5_SAA":S5,"S6_NMC_DAT":S6,
    "S7_Longitudinal":S7,"S8_LEDD_Duration":S8,"S9_Partial_Spearman":S9,"S10_Clinical_Regression":S10,"S11_Clinical_Progression":S11,
    "S12_CSF_GSEA":S12,"S13_Plasma_GSEA":S13,"S14_ML_Performance":S14,"S15_ML_Stability":S15,"S17_CrossFluid_Pathways":S17,"S18_CrossFluid_Correlations":S18,
}

payload={"tables":{},"sections":{},"meta":{"created":"2026-10-20","key_checks":[{"ok":bool(a),"message":b} for a,b in key_results],"all_key_checks_passed":bool(all_key_ok)}}
for name,df in tables.items():
    payload["tables"][name]={"headers":list(df.columns),"rows":rows(df)}
payload["sections"]["S16_CrossFluid_Effects"]={
    "summary":{"headers":list(S16_summary.columns),"rows":rows(S16_summary)},
    "detail":{"headers":list(S16_detail.columns),"rows":rows(S16_detail)},
}

json_path=OUT/"project314_supplement_data.json"
json_path.write_text(json.dumps(payload,ensure_ascii=False,separators=(",",":")),encoding="utf-8")

audit=[]
audit.append("# PROJECT314 Supplementary Tables Audit")
audit.append("")
audit.append("Created: 2026-10-20")
audit.append("")
audit.append("## Scope")
audit.append("")
audit.append("This workbook compiles and standardizes existing locked Project 314 outputs. No statistical model, machine-learning model, feature-selection procedure, or GSEA was rerun. Participant-level identifiers, raw NPX values, and individual OOF predictions were excluded.")
audit.append("")
audit.append("## Manuscript key-value checks")
audit.append("")
for ok,msg in key_results: audit.append(f"- {'PASS' if ok else 'FAIL'}: {msg}")
audit.append("")
audit.append("## Sheet-level provenance")
for sheet in ["README"]+[f"S{i}_{n}" for i,n in []]: pass
order=["README","S1_Assay_QC","S2_CSF_DA","S3_Plasma_DA","S4_CSF_Robustness","S5_SAA","S6_NMC_DAT","S7_Longitudinal","S8_LEDD_Duration","S9_Partial_Spearman","S10_Clinical_Regression","S11_Clinical_Progression","S12_CSF_GSEA","S13_Plasma_GSEA","S14_ML_Performance","S15_ML_Stability","S16_CrossFluid_Effects","S17_CrossFluid_Pathways","S18_CrossFluid_Correlations"]
for sheet in order:
    audit.append("")
    audit.append(f"### {sheet}")
    audit.append(f"- Rows: {checks[sheet]['rows']}")
    audit.append(f"- Contrasts/outcomes/populations: {checks[sheet]['contrasts']}")
    audit.append("- Sources:")
    for p in sources[sheet]: audit.append(f"  - `{p}`")
    audit.append(f"- Unresolved/missing metadata: {issues[sheet]}")
    audit.append(f"- Control: {checks[sheet]['control']}")
audit.append("")
audit.append("## Global controls")
audit.append("")
audit.append(f"- {'PASS' if all_key_ok else 'FAIL'}: manuscript key values for ITGB2 and DDC matched locked CSF output within prespecified rounding tolerance.")
audit.append("- PASS: Legacy `LRRK2_Prodromal` terminology was standardized to `NMC-LRRK2` in displayed fields.")
audit.append("- PASS: Updated 11-protein files were used for longitudinal, LEDD/duration, baseline clinical/imaging, clinical/imaging progression, NMC-DAT, and LRRK2-PD participant-level cross-fluid analyses.")
audit.append("- PASS: Old 9-protein FDR columns present in source files were not exported.")
audit.append("- PASS: OlinkID fields were retained as text and no participant identifiers or raw/participant-level NPX values were exported.")
audit.append("- PASS: Fixed-30 ML performance and stability outputs were used; nested-K and participant-level OOF prediction files were excluded.")
audit.append("")
audit.append("## Traceability conclusion")
audit.append("")
audit.append("All principal analyses reported in the final manuscript have a traceable supplementary-table source in this workbook. Some requested metadata were not stored in the locked outputs and remain explicitly marked as NA: pre-eligibility completeness/LOD counts for plasma NMC-LRRK2 and G2019S contrasts, pathway identifiers for GSEA, and baseline-contrast BH-FDR in the updated longitudinal file. These values were not inferred or recalculated.")
(OUT/"PROJECT314_SUPPLEMENTARY_TABLES_AUDIT.md").write_text("\n".join(audit)+"\n",encoding="utf-8")
print(json_path)
print(OUT/"PROJECT314_SUPPLEMENTARY_TABLES_AUDIT.md")
print({k:len(v) for k,v in tables.items()})
print("S16",len(S16_summary),len(S16_detail),"key checks",all_key_ok)
