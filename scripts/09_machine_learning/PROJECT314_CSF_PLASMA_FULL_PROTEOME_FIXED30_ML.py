#!/usr/bin/env python3
"""
PPMI Project 314 — full-proteome fixed-30 internal ML analysis

Runs four prespecified binary contrasts independently in CSF and plasma using
the locked analysis-ready files. All eligibility filtering, imputation,
zero-variance removal, ExtraTrees ranking, and model fitting occur within each
training fold. No cohort reconstruction or proteomic QC is performed.

This script does not run nested-K selection, batch analyses, SHAP, alternative
classifiers, permutation tests, external validation, pathway analyses,
longitudinal analyses, or clinical-progression analyses.
"""

from __future__ import annotations

import gc
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as pads
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler


# ============================================================================
# Locked inputs and fixed analysis settings
# ============================================================================

DOWNLOADS = Path("work")

FLUIDS = {
    "CSF": {
        "participants": DOWNLOADS
        / "PROJECT314_CSF_BASELINE_PARTICIPANTS_CURATED_GENETIC_20260920.csv",
        "assays": DOWNLOADS / "PROJECT314_CSF_BASELINE_ASSAYS.csv",
        "values": DOWNLOADS / "PROJECT314_CSF_BASELINE_VALUES.parquet",
        "expected": {
            "Healthy_Control": 117,
            "Sporadic_PD": 458,
            "LRRK2_Prodromal": 121,
            "LRRK2_PD": 93,
        },
    },
    "Plasma": {
        "participants": DOWNLOADS
        / "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
        / "PROJECT314_PLASMA_BASELINE_PARTICIPANTS.csv",
        "assays": DOWNLOADS
        / "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
        / "PROJECT314_PLASMA_BASELINE_ASSAYS.csv",
        "values": DOWNLOADS
        / "PROJECT314_PLASMA_BASELINE_ANALYSIS_READY_20260922_v3"
        / "PROJECT314_PLASMA_BASELINE_VALUES.parquet",
        "expected": {
            "Healthy_Control": 74,
            "Sporadic_PD": 362,
            "LRRK2_Prodromal": 122,
            "LRRK2_PD": 54,
        },
    },
}

CONTRASTS = (
    ("LRRK2_PD_vs_Healthy_Control", "LRRK2_PD", "Healthy_Control"),
    ("LRRK2_PD_vs_Sporadic_PD", "LRRK2_PD", "Sporadic_PD"),
    (
        "LRRK2_Prodromal_vs_Healthy_Control",
        "LRRK2_Prodromal",
        "Healthy_Control",
    ),
    ("LRRK2_Prodromal_vs_LRRK2_PD", "LRRK2_Prodromal", "LRRK2_PD"),
)

OUTPUT_DIR = DOWNLOADS / (
    "PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_INTERNAL_ML_20260926"
)
WORK_DIR = Path(str(OUTPUT_DIR) + "_INCOMPLETE")
SCRIPT_NAME = "PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_ML.py"

N_SPLITS = 5
N_REPEATS = 10
CV_RANDOM_STATE = 314
N_SELECTED_PROTEINS = 30
N_TREES = 100
MIN_NONMISSING = 0.80
MIN_ABOVE_LOD = 0.50

MODEL_NAMES = ("Age_Sex", "Proteomic_ML", "Age_Sex_Proteomic_ML")


# ============================================================================
# General helpers
# ============================================================================


def normalize_patno(series: pd.Series) -> pd.Series:
    x = series.astype("string").str.strip()
    x = x.str.replace(r"\.0+$", "", regex=True)
    return x.replace({"": pd.NA, "NA": pd.NA, "nan": pd.NA, "None": pd.NA})


def normalize_group(series: pd.Series) -> pd.Series:
    key = series.astype("string").str.strip().str.upper()
    key = key.str.replace(r"[^A-Z0-9]+", "_", regex=True).str.strip("_")
    canonical = {
        "LRRK2_PD": "LRRK2_PD",
        "SPORADIC_PD": "Sporadic_PD",
        "HEALTHY_CONTROL": "Healthy_Control",
        "LRRK2_PRODROMAL": "LRRK2_Prodromal",
    }
    return key.map(canonical).fillna(key)


def as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    x = series.astype("string").str.strip().str.upper()
    return x.isin({"TRUE", "T", "1", "YES", "Y"})


def first_existing(frame: pd.DataFrame, candidates: tuple[str, ...]) -> str:
    for column in candidates:
        if column in frame.columns:
            return column
    raise KeyError(f"None of these required columns was found: {candidates}")


def one_hot_encoder() -> OneHotEncoder:
    try:
        return OneHotEncoder(
            handle_unknown="ignore", drop="if_binary", sparse_output=False
        )
    except TypeError:
        return OneHotEncoder(handle_unknown="ignore", drop="if_binary", sparse=False)


def positive_probability(model, matrix: np.ndarray) -> np.ndarray:
    """Return the probability for explicitly encoded class 1."""
    classes = np.asarray(model.classes_)
    positive_column = np.flatnonzero(classes == 1)
    if positive_column.size != 1:
        raise RuntimeError(
            f"Expected class 1 exactly once in model.classes_; found {classes!r}."
        )
    probability = model.predict_proba(matrix)[:, int(positive_column[0])]
    if np.any(~np.isfinite(probability)) or np.any(
        (probability < 0) | (probability > 1)
    ):
        raise RuntimeError("Invalid predicted probability encountered.")
    return probability


def metric_pair(y: np.ndarray, probability: np.ndarray) -> tuple[float, float]:
    return (
        float(roc_auc_score(y, probability)),
        float(average_precision_score(y, probability)),
    )


def write_csv_atomic(frame: pd.DataFrame, path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(temporary, index=False, na_rep="")
    os.replace(temporary, path)


def write_text_atomic(lines: list[str], path: Path) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    os.replace(temporary, path)


def validate_paths() -> None:
    required = []
    for config in FLUIDS.values():
        required.extend([config["participants"], config["assays"], config["values"]])
    missing = [str(path) for path in required if not Path(path).exists()]
    if missing:
        raise FileNotFoundError("Missing locked input(s):\n" + "\n".join(missing))
    if OUTPUT_DIR.exists():
        raise FileExistsError(f"Output directory exists: {OUTPUT_DIR}")
    if WORK_DIR.exists():
        if any(WORK_DIR.iterdir()):
            raise FileExistsError(
                f"Non-empty incomplete directory exists; inspect it first:\n{WORK_DIR}"
            )
        WORK_DIR.rmdir()


# ============================================================================
# Locked participant, assay, and values loading
# ============================================================================


def load_participants(fluid: str, config: dict) -> pd.DataFrame:
    source = pd.read_csv(config["participants"], low_memory=False)
    patno_column = first_existing(source, ("PATNO", "patno"))
    group_column = first_existing(source, ("FINAL_GROUP", "GROUP"))
    age_column = first_existing(
        source, ("ANALYSIS_AGE", "BASELINE_AGE", "AGE", "age")
    )
    sex_column = first_existing(
        source, ("SEX", "ANALYSIS_SEX", "BASELINE_SEX", "sex")
    )
    eligibility_column = first_existing(
        source,
        ("PRIMARY_SAMPLE_ELIGIBLE", "PRIMARY_ELIGIBLE"),
    )

    participants = pd.DataFrame(
        {
            "PATNO": normalize_patno(source[patno_column]),
            "FINAL_GROUP": normalize_group(source[group_column]),
            "AGE": pd.to_numeric(source[age_column], errors="coerce"),
            "SEX": source[sex_column].astype("string").str.strip(),
            "PRIMARY_SAMPLE_ELIGIBLE": as_bool(source[eligibility_column]),
        }
    )
    expected = config["expected"]
    participants = participants.loc[
        participants["PRIMARY_SAMPLE_ELIGIBLE"]
        & participants["FINAL_GROUP"].isin(expected)
    ].copy()

    if participants["PATNO"].isna().any() or participants["PATNO"].duplicated().any():
        raise RuntimeError(f"{fluid}: missing or duplicated PATNO in locked groups.")
    if participants[["AGE", "SEX"]].isna().any().any():
        raise RuntimeError(f"{fluid}: missing baseline age or sex in locked groups.")
    if (participants["SEX"].astype(str).str.strip() == "").any():
        raise RuntimeError(f"{fluid}: blank baseline sex in locked groups.")

    observed = (
        participants.groupby("FINAL_GROUP")["PATNO"].nunique().to_dict()
    )
    if observed != expected:
        raise RuntimeError(
            f"{fluid}: locked counts do not match. Observed={observed}; "
            f"expected={expected}"
        )
    return participants.sort_values(["FINAL_GROUP", "PATNO"]).reset_index(drop=True)


def load_assays(config: dict) -> pd.DataFrame:
    assays = pd.read_csv(config["assays"], low_memory=False)
    olink_column = first_existing(assays, ("OlinkID", "OLINKID"))
    assays["OlinkID"] = assays[olink_column].astype("string").str.strip()
    if assays["OlinkID"].isna().any() or assays["OlinkID"].duplicated().any():
        raise RuntimeError("Missing or duplicated OlinkID in locked assay table.")
    keep = ["OlinkID"]
    for column in ("Assay", "UniProt", "Panel"):
        if column in assays.columns:
            keep.append(column)
    return assays[keep].copy()


def load_values_matrix(
    fluid: str,
    config: dict,
    participants: pd.DataFrame,
    assays: pd.DataFrame,
) -> tuple[np.ndarray, np.ndarray]:
    dataset = pads.dataset(str(config["values"]), format="parquet")
    required = {"PATNO", "OlinkID", "NPX_PRIMARY", "ABOVE_LOD_PRIMARY"}
    missing = required - set(dataset.schema.names)
    if missing:
        raise RuntimeError(f"{fluid}: values parquet lacks {sorted(missing)}")

    participant_ids = participants["PATNO"].tolist()
    assay_ids = assays["OlinkID"].tolist()
    participant_index = {value: index for index, value in enumerate(participant_ids)}
    assay_index = {value: index for index, value in enumerate(assay_ids)}

    patno_type = str(dataset.schema.field("PATNO").type).lower()
    numeric_patno = any(token in patno_type for token in ("int", "float", "double"))
    filter_ids = (
        [float(value) for value in participant_ids]
        if numeric_patno
        else participant_ids
    )

    npx = np.full(
        (len(participant_ids), len(assay_ids)), np.nan, dtype=np.float32
    )
    above_lod = np.zeros((len(participant_ids), len(assay_ids)), dtype=bool)
    seen = np.zeros((len(participant_ids), len(assay_ids)), dtype=bool)

    scanner = dataset.scanner(
        columns=["PATNO", "OlinkID", "NPX_PRIMARY", "ABOVE_LOD_PRIMARY"],
        filter=pads.field("PATNO").isin(filter_ids),
        batch_size=262_144,
        use_threads=True,
    )
    for record_batch in scanner.to_batches():
        frame = record_batch.to_pandas()
        frame["PATNO"] = normalize_patno(frame["PATNO"])
        frame["OlinkID"] = frame["OlinkID"].astype("string").str.strip()
        if frame.duplicated(["PATNO", "OlinkID"]).any():
            raise RuntimeError(f"{fluid}: duplicate PATNO x OlinkID within a batch.")
        row_index = frame["PATNO"].map(participant_index)
        column_index = frame["OlinkID"].map(assay_index)
        if row_index.isna().any() or column_index.isna().any():
            raise RuntimeError(f"{fluid}: could not align PATNO or OlinkID.")
        rows = row_index.to_numpy(dtype=int)
        columns = column_index.to_numpy(dtype=int)
        if seen[rows, columns].any():
            raise RuntimeError(f"{fluid}: duplicate PATNO x OlinkID across batches.")
        seen[rows, columns] = True
        npx[rows, columns] = pd.to_numeric(
            frame["NPX_PRIMARY"], errors="coerce"
        ).to_numpy(dtype=np.float32)
        above_lod[rows, columns] = as_bool(
            frame["ABOVE_LOD_PRIMARY"]
        ).to_numpy(dtype=bool)

    if np.any(seen.sum(axis=1) == 0):
        missing_ids = participants.loc[seen.sum(axis=1) == 0, "PATNO"].tolist()
        raise RuntimeError(
            f"{fluid}: no analysis-ready rows for participant(s): "
            + ", ".join(missing_ids[:20])
        )
    return npx, above_lod


# ============================================================================
# Fold-specific preprocessing and fixed-30 models
# ============================================================================


def eligible_assay_indices(
    training_npx: np.ndarray,
    training_above_lod: np.ndarray,
    y_train: np.ndarray,
) -> np.ndarray:
    eligible = np.ones(training_npx.shape[1], dtype=bool)
    above_in_either_group = np.zeros(training_npx.shape[1], dtype=bool)
    for group_value in (0, 1):
        group_rows = y_train == group_value
        if group_rows.sum() == 0:
            raise RuntimeError("Training fold lacks one outcome class.")
        measured = ~np.isnan(training_npx[group_rows, :])
        eligible &= measured.mean(axis=0) >= MIN_NONMISSING
        numerator = np.sum(
            training_above_lod[group_rows, :] & measured,
            axis=0,
        )
        denominator = measured.sum(axis=0)
        above_fraction = np.divide(
            numerator,
            denominator,
            out=np.zeros_like(numerator, dtype=float),
            where=denominator > 0,
        )
        above_in_either_group |= above_fraction >= MIN_ABOVE_LOD
    return np.flatnonzero(eligible & above_in_either_group)


def prepare_fold(
    training_raw: np.ndarray,
    test_raw: np.ndarray,
    training_above_lod: np.ndarray,
    y_train: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    eligible = eligible_assay_indices(
        training_raw, training_above_lod, y_train
    )
    training = training_raw[:, eligible].astype(np.float64, copy=True)
    test = test_raw[:, eligible].astype(np.float64, copy=True)

    medians = np.nanmedian(training, axis=0)
    finite_median = np.isfinite(medians)
    eligible = eligible[finite_median]
    training = training[:, finite_median]
    test = test[:, finite_median]
    medians = medians[finite_median]

    train_missing = np.isnan(training)
    test_missing = np.isnan(test)
    if train_missing.any():
        training[train_missing] = np.take(medians, np.where(train_missing)[1])
    if test_missing.any():
        test[test_missing] = np.take(medians, np.where(test_missing)[1])

    variance = np.var(training, axis=0)
    nonzero = np.isfinite(variance) & (variance > 0)
    eligible = eligible[nonzero]
    training = training[:, nonzero]
    test = test[:, nonzero]

    if eligible.size < N_SELECTED_PROTEINS:
        raise RuntimeError(
            f"Only {eligible.size} eligible nonzero-variance proteins remain; "
            f"cannot select {N_SELECTED_PROTEINS}."
        )
    return training, test, eligible


def fit_selector(
    training: np.ndarray,
    y_train: np.ndarray,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    selector = ExtraTreesClassifier(
        n_estimators=N_TREES,
        class_weight="balanced",
        random_state=seed,
        n_jobs=-1,
    )
    selector.fit(training, y_train)
    importance = np.asarray(selector.feature_importances_, dtype=float)
    order = np.lexsort((np.arange(len(importance)), -importance))
    selected = order[:N_SELECTED_PROTEINS]
    if len(selected) != N_SELECTED_PROTEINS:
        raise RuntimeError("Feature selector did not return exactly 30 proteins.")
    return selected, importance


def fit_random_forest(
    training: np.ndarray,
    y_train: np.ndarray,
    seed: int,
) -> RandomForestClassifier:
    model = RandomForestClassifier(
        n_estimators=N_TREES,
        criterion="gini",
        max_features="sqrt",
        class_weight="balanced",
        random_state=seed,
        n_jobs=-1,
    )
    model.fit(training, y_train)
    return model


def age_sex_pipeline(seed: int) -> Pipeline:
    preprocessor = ColumnTransformer(
        transformers=[
            (
                "age",
                Pipeline(
                    [
                        ("impute", SimpleImputer(strategy="median")),
                        ("scale", StandardScaler()),
                    ]
                ),
                ["AGE"],
            ),
            (
                "sex",
                Pipeline(
                    [
                        ("impute", SimpleImputer(strategy="most_frequent")),
                        ("encode", one_hot_encoder()),
                    ]
                ),
                ["SEX"],
            ),
        ],
        sparse_threshold=0,
    )
    return Pipeline(
        [
            ("preprocess", preprocessor),
            (
                "model",
                LogisticRegression(
                    penalty="l2",
                    solver="liblinear",
                    max_iter=10_000,
                    random_state=seed,
                ),
            ),
        ]
    )


# ============================================================================
# One fluid-by-contrast analysis
# ============================================================================


def run_one_contrast(
    fluid: str,
    contrast_name: str,
    positive_group: str,
    negative_group: str,
    all_participants: pd.DataFrame,
    all_npx: np.ndarray,
    all_above_lod: np.ndarray,
    assays: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    selected_rows = all_participants["FINAL_GROUP"].isin(
        [positive_group, negative_group]
    ).to_numpy()
    participants = all_participants.loc[selected_rows].copy().reset_index(drop=True)
    npx = all_npx[selected_rows, :]
    above_lod = all_above_lod[selected_rows, :]
    participants["OUTCOME"] = (
        participants["FINAL_GROUP"] == positive_group
    ).astype(int)
    y = participants["OUTCOME"].to_numpy(dtype=int)

    n_positive = int(y.sum())
    n_negative = int((y == 0).sum())
    expected = FLUIDS[fluid]["expected"]
    if n_positive != expected[positive_group] or n_negative != expected[negative_group]:
        raise RuntimeError(
            f"{fluid}, {contrast_name}: observed {n_positive} vs {n_negative}; "
            f"expected {expected[positive_group]} vs {expected[negative_group]}."
        )

    splitter = RepeatedStratifiedKFold(
        n_splits=N_SPLITS,
        n_repeats=N_REPEATS,
        random_state=CV_RANDOM_STATE,
    )
    repeat_probability = {
        repeat: {
            model: np.full(len(participants), np.nan, dtype=float)
            for model in MODEL_NAMES
        }
        for repeat in range(1, N_REPEATS + 1)
    }
    feature_rows: list[dict] = []
    eligible_counts: list[int] = []
    class_validations: list[dict] = []

    for split_index, (train_index, test_index) in enumerate(
        splitter.split(np.zeros(len(y)), y), start=1
    ):
        repeat = (split_index - 1) // N_SPLITS + 1
        fold = (split_index - 1) % N_SPLITS + 1
        seed = CV_RANDOM_STATE * 1000 + split_index

        if np.intersect1d(train_index, test_index).size:
            raise RuntimeError("Participant overlap between training and test folds.")
        if not np.array_equal(
            np.sort(np.concatenate([train_index, test_index])),
            np.arange(len(y)),
        ):
            raise RuntimeError("Outer fold does not partition the full contrast cohort.")

        training, test, eligible = prepare_fold(
            npx[train_index, :],
            npx[test_index, :],
            above_lod[train_index, :],
            y[train_index],
        )
        eligible_counts.append(int(len(eligible)))
        selected_local, selector_importance = fit_selector(
            training, y[train_index], seed
        )
        selected_global = eligible[selected_local]
        if len(np.unique(selected_global)) != N_SELECTED_PROTEINS:
            raise RuntimeError("Selected protein identifiers are not unique.")

        proteomic_model = fit_random_forest(
            training[:, selected_local], y[train_index], seed
        )
        proteomic_probability = positive_probability(
            proteomic_model, test[:, selected_local]
        )

        covariate_model = age_sex_pipeline(seed)
        train_covariates = participants.loc[train_index, ["AGE", "SEX"]]
        test_covariates = participants.loc[test_index, ["AGE", "SEX"]]
        covariate_model.fit(train_covariates, y[train_index])
        transformed_train = covariate_model.named_steps["preprocess"].transform(
            train_covariates
        )
        transformed_test = covariate_model.named_steps["preprocess"].transform(
            test_covariates
        )
        age_sex_probability = positive_probability(
            covariate_model.named_steps["model"], transformed_test
        )

        combined_train = np.column_stack(
            [training[:, selected_local], transformed_train]
        )
        combined_test = np.column_stack([test[:, selected_local], transformed_test])
        combined_model = fit_random_forest(combined_train, y[train_index], seed)
        combined_probability = positive_probability(combined_model, combined_test)

        probabilities = {
            "Age_Sex": age_sex_probability,
            "Proteomic_ML": proteomic_probability,
            "Age_Sex_Proteomic_ML": combined_probability,
        }
        for model_name, probability in probabilities.items():
            if np.isfinite(repeat_probability[repeat][model_name][test_index]).any():
                raise RuntimeError("A participant received two predictions in one repeat.")
            repeat_probability[repeat][model_name][test_index] = probability

        class_validations.append(
            {
                "Age_Sex": covariate_model.named_steps["model"].classes_.tolist(),
                "Proteomic_ML": proteomic_model.classes_.tolist(),
                "Age_Sex_Proteomic_ML": combined_model.classes_.tolist(),
            }
        )

        for rank, (local_column, global_column) in enumerate(
            zip(selected_local, selected_global), start=1
        ):
            feature_rows.append(
                {
                    "fluid": fluid,
                    "contrast": contrast_name,
                    "positive_class": positive_group,
                    "negative_class": negative_group,
                    "repeat": repeat,
                    "fold": fold,
                    "OlinkID": assays.iloc[int(global_column)]["OlinkID"],
                    "selection_rank": rank,
                    "ExtraTrees_importance": selector_importance[int(local_column)],
                    "RandomForest_importance_Proteomic_ML": (
                        proteomic_model.feature_importances_[rank - 1]
                    ),
                    "RandomForest_importance_Combined": (
                        combined_model.feature_importances_[rank - 1]
                    ),
                }
            )

        print(
            f"{fluid} | {contrast_name} | split {split_index:02d}/50 | "
            f"eligible={len(eligible)} | selected=30",
            flush=True,
        )

    for validation in class_validations:
        for model_name in MODEL_NAMES:
            if validation[model_name] != [0, 1]:
                raise RuntimeError(
                    f"{fluid}, {contrast_name}, {model_name}: invalid classes_ "
                    f"{validation[model_name]}"
                )

    repeat_metric_rows = []
    averaged_predictions = participants[
        ["PATNO", "FINAL_GROUP", "OUTCOME", "AGE", "SEX"]
    ].copy()
    averaged_predictions.insert(0, "contrast", contrast_name)
    averaged_predictions.insert(0, "fluid", fluid)
    averaged_predictions["positive_class"] = positive_group
    averaged_predictions["negative_class"] = negative_group

    for model_name in MODEL_NAMES:
        prediction_matrix = np.vstack(
            [
                repeat_probability[repeat][model_name]
                for repeat in range(1, N_REPEATS + 1)
            ]
        )
        if np.isnan(prediction_matrix).any():
            raise RuntimeError(
                f"{fluid}, {contrast_name}, {model_name}: missing OOF prediction."
            )
        for repeat in range(1, N_REPEATS + 1):
            roc_auc, average_precision = metric_pair(
                y, prediction_matrix[repeat - 1, :]
            )
            repeat_metric_rows.append(
                {
                    "fluid": fluid,
                    "contrast": contrast_name,
                    "model": model_name,
                    "repeat": repeat,
                    "ROC_AUC": roc_auc,
                    "Average_Precision": average_precision,
                }
            )
        averaged_predictions[f"OOF_probability_{model_name}"] = (
            prediction_matrix.mean(axis=0)
        )
        averaged_predictions[f"N_OOF_predictions_{model_name}"] = N_REPEATS

    repeat_metrics = pd.DataFrame(repeat_metric_rows)
    performance_rows = []
    proteomic_repeat = repeat_metrics.loc[
        repeat_metrics["model"] == "Proteomic_ML"
    ].sort_values("repeat")
    combined_repeat = repeat_metrics.loc[
        repeat_metrics["model"] == "Age_Sex_Proteomic_ML"
    ].sort_values("repeat")
    delta_roc = (
        combined_repeat["ROC_AUC"].to_numpy()
        - proteomic_repeat["ROC_AUC"].to_numpy()
    )
    delta_ap = (
        combined_repeat["Average_Precision"].to_numpy()
        - proteomic_repeat["Average_Precision"].to_numpy()
    )

    for model_name in MODEL_NAMES:
        model_repeat = repeat_metrics.loc[repeat_metrics["model"] == model_name]
        averaged_probability = averaged_predictions[
            f"OOF_probability_{model_name}"
        ].to_numpy(dtype=float)
        averaged_roc, averaged_ap = metric_pair(y, averaged_probability)
        performance_rows.append(
            {
                "fluid": fluid,
                "contrast": contrast_name,
                "positive_class": positive_group,
                "negative_class": negative_group,
                "N_positive": n_positive,
                "N_negative": n_negative,
                "positive_class_prevalence": float(y.mean()),
                "model": model_name,
                "mean_ROC_AUC_across_repeats": model_repeat["ROC_AUC"].mean(),
                "SD_ROC_AUC_across_repeats": model_repeat["ROC_AUC"].std(ddof=1),
                "mean_Average_Precision_across_repeats": model_repeat[
                    "Average_Precision"
                ].mean(),
                "SD_Average_Precision_across_repeats": model_repeat[
                    "Average_Precision"
                ].std(ddof=1),
                "ROC_AUC_from_averaged_OOF_probability": averaged_roc,
                "Average_Precision_from_averaged_OOF_probability": averaged_ap,
                "mean_predicted_P_positive_in_positive_group": float(
                    averaged_probability[y == 1].mean()
                ),
                "mean_predicted_P_positive_in_negative_group": float(
                    averaged_probability[y == 0].mean()
                ),
                "paired_mean_Delta_ROC_vs_Proteomic_ML": (
                    float(delta_roc.mean())
                    if model_name == "Age_Sex_Proteomic_ML"
                    else np.nan
                ),
                "paired_SD_Delta_ROC_vs_Proteomic_ML": (
                    float(delta_roc.std(ddof=1))
                    if model_name == "Age_Sex_Proteomic_ML"
                    else np.nan
                ),
                "paired_mean_Delta_AP_vs_Proteomic_ML": (
                    float(delta_ap.mean())
                    if model_name == "Age_Sex_Proteomic_ML"
                    else np.nan
                ),
                "paired_SD_Delta_AP_vs_Proteomic_ML": (
                    float(delta_ap.std(ddof=1))
                    if model_name == "Age_Sex_Proteomic_ML"
                    else np.nan
                ),
                "minimum_training_fold_eligible_proteins": min(eligible_counts),
                "maximum_training_fold_eligible_proteins": max(eligible_counts),
            }
        )

    feature_folds = pd.DataFrame(feature_rows)
    stability = (
        feature_folds.groupby(["fluid", "contrast", "OlinkID"], as_index=False)
        .agg(
            selected_fold_count=("OlinkID", "size"),
            mean_selection_rank_when_selected=("selection_rank", "mean"),
            mean_ExtraTrees_importance_when_selected=(
                "ExtraTrees_importance",
                "mean",
            ),
            mean_RF_importance_Proteomic_when_selected=(
                "RandomForest_importance_Proteomic_ML",
                "mean",
            ),
            mean_RF_importance_Combined_when_selected=(
                "RandomForest_importance_Combined",
                "mean",
            ),
        )
    )
    stability["selected_fold_percent"] = (
        100.0 * stability["selected_fold_count"] / (N_SPLITS * N_REPEATS)
    )
    stability = stability.merge(assays, on="OlinkID", how="left")
    stability["positive_class"] = positive_group
    stability["negative_class"] = negative_group
    stability = stability.sort_values(
        [
            "selected_fold_count",
            "mean_selection_rank_when_selected",
            "mean_ExtraTrees_importance_when_selected",
            "OlinkID",
        ],
        ascending=[False, True, False, True],
    ).reset_index(drop=True)
    stability.insert(2, "stability_rank", np.arange(1, len(stability) + 1))

    validation = {
        "fluid": fluid,
        "contrast": contrast_name,
        "N_positive": n_positive,
        "N_negative": n_negative,
        "minimum_eligible": min(eligible_counts),
        "maximum_eligible": max(eligible_counts),
        "all_folds_selected_exactly_30": bool(
            feature_folds.groupby(["repeat", "fold"]).size().eq(30).all()
        ),
        "ten_predictions_per_participant_per_model": True,
        "positive_probability_validated_from_classes": True,
        "participant_fold_separation_validated": True,
    }
    return (
        pd.DataFrame(performance_rows),
        stability,
        averaged_predictions,
        validation,
    )


# ============================================================================
# Summary and main workflow
# ============================================================================


def build_summary(
    performance: pd.DataFrame,
    stability: pd.DataFrame,
    validations: list[dict],
) -> list[str]:
    lines = [
        "# Project 314 full-proteome fixed-30 internal ML analysis",
        "",
        "## Analysis",
        "",
        "- CSF and plasma were analyzed independently using locked analysis-ready data.",
        "- Each contrast used repeated stratified 5-fold cross-validation with 10 repeats.",
        "- Protein eligibility, median imputation, zero-variance removal, ExtraTrees ranking, and fixed top-30 selection were performed using training participants only.",
        "- LRRK2_PD or LRRK2_Prodromal, whichever was named first, was encoded as class 1. Probability columns were located explicitly from model.classes_; no probabilities or AUCs were reversed.",
        "- Reported mean and SD metrics summarize the 10 complete out-of-fold repeats. Averaged participant-level OOF probabilities were retained for later ROC and precision-recall curves.",
        "",
        "## Performance",
        "",
    ]

    for fluid in FLUIDS:
        lines.extend([f"### {fluid}", ""])
        for contrast_name, positive_group, negative_group in CONTRASTS:
            subset = performance.loc[
                (performance["fluid"] == fluid)
                & (performance["contrast"] == contrast_name)
            ]
            first = subset.iloc[0]
            lines.append(
                f"#### {positive_group} vs {negative_group} "
                f"(n={int(first.N_positive)} vs {int(first.N_negative)}; "
                f"positive-class prevalence={first.positive_class_prevalence:.3f})"
            )
            lines.append("")
            for row in subset.itertuples(index=False):
                lines.append(
                    f"- {row.model}: mean ROC-AUC={row.mean_ROC_AUC_across_repeats:.3f} "
                    f"(SD {row.SD_ROC_AUC_across_repeats:.3f}); mean average "
                    f"precision={row.mean_Average_Precision_across_repeats:.3f} "
                    f"(SD {row.SD_Average_Precision_across_repeats:.3f})."
                )
            combined = subset.loc[
                subset["model"] == "Age_Sex_Proteomic_ML"
            ].iloc[0]
            lines.append(
                f"- Combined minus proteomic-only, paired across repeats: "
                f"Delta ROC-AUC={combined.paired_mean_Delta_ROC_vs_Proteomic_ML:.3f} "
                f"(SD {combined.paired_SD_Delta_ROC_vs_Proteomic_ML:.3f}); "
                f"Delta AP={combined.paired_mean_Delta_AP_vs_Proteomic_ML:.3f} "
                f"(SD {combined.paired_SD_Delta_AP_vs_Proteomic_ML:.3f})."
            )
            top = stability.loc[
                (stability["fluid"] == fluid)
                & (stability["contrast"] == contrast_name)
            ].head(10)
            labels = []
            for row in top.itertuples(index=False):
                assay = getattr(row, "Assay", None)
                label = (
                    str(assay)
                    if assay is not None and pd.notna(assay) and str(assay).strip()
                    else row.OlinkID
                )
                labels.append(f"{label} ({int(row.selected_fold_count)}/50)")
            lines.append("- Ten most stable features: " + "; ".join(labels) + ".")
            lines.append("")

    lines.extend(["## Validation", ""])
    for validation in validations:
        lines.append(
            f"- {validation['fluid']} — {validation['contrast']}: "
            f"{validation['N_positive']} positive and "
            f"{validation['N_negative']} negative participants; eligible proteins "
            f"per training fold {validation['minimum_eligible']}–"
            f"{validation['maximum_eligible']}; exactly 30 selected in every fold; "
            "10 held-out predictions per participant; no training/test overlap; "
            "class-probability direction validated."
        )

    lines.extend(
        [
            "",
            "## Interpretation boundary",
            "",
            "These are exploratory internally cross-validated discrimination estimates. They do not define a finalized biomarker panel, establish external validity, demonstrate clinical utility, or replace genetic testing.",
        ]
    )
    return lines


def main() -> None:
    validate_paths()
    WORK_DIR.mkdir(parents=False, exist_ok=False)

    try:
        performance_parts = []
        stability_parts = []
        prediction_parts = []
        validations = []

        for fluid, config in FLUIDS.items():
            print(f"Loading locked {fluid} analysis-ready data...", flush=True)
            participants = load_participants(fluid, config)
            assays = load_assays(config)
            npx, above_lod = load_values_matrix(
                fluid, config, participants, assays
            )

            for contrast_name, positive_group, negative_group in CONTRASTS:
                print(f"Starting {fluid}: {contrast_name}", flush=True)
                performance, stability, predictions, validation = run_one_contrast(
                    fluid,
                    contrast_name,
                    positive_group,
                    negative_group,
                    participants,
                    npx,
                    above_lod,
                    assays,
                )
                performance_parts.append(performance)
                stability_parts.append(stability)
                prediction_parts.append(predictions)
                validations.append(validation)

            del npx, above_lod
            gc.collect()

        combined_performance = pd.concat(performance_parts, ignore_index=True)
        combined_stability = pd.concat(stability_parts, ignore_index=True)
        combined_predictions = pd.concat(prediction_parts, ignore_index=True)

        expected_performance_rows = len(FLUIDS) * len(CONTRASTS) * len(MODEL_NAMES)
        if len(combined_performance) != expected_performance_rows:
            raise RuntimeError("Unexpected number of combined performance rows.")
        if not all(item["all_folds_selected_exactly_30"] for item in validations):
            raise RuntimeError("At least one fold did not select exactly 30 proteins.")

        write_csv_atomic(
            combined_performance,
            WORK_DIR / "PROJECT314_CSF_PLASMA_FIXED30_PERFORMANCE.csv",
        )
        write_csv_atomic(
            combined_stability,
            WORK_DIR / "PROJECT314_CSF_PLASMA_FIXED30_FEATURE_STABILITY.csv",
        )
        write_csv_atomic(
            combined_predictions,
            WORK_DIR / "PROJECT314_CSF_PLASMA_FIXED30_OOF_PREDICTIONS.csv",
        )
        write_text_atomic(
            build_summary(combined_performance, combined_stability, validations),
            WORK_DIR / "PROJECT314_CSF_PLASMA_FIXED30_SUMMARY.md",
        )
        shutil.copy2(Path(__file__).resolve(), WORK_DIR / SCRIPT_NAME)

        os.replace(WORK_DIR, OUTPUT_DIR)
        print("Project 314 CSF and plasma fixed-30 internal ML analysis complete.")
        print(OUTPUT_DIR)

    except Exception:
        print(
            "The run failed. Locked inputs were not modified. Partial outputs, if "
            f"any, remain in:\n{WORK_DIR}",
            file=sys.stderr,
        )
        raise


if __name__ == "__main__":
    main()
