#!/usr/bin/env python3
"""
Recover repeat-specific OOF predictions for the locked fixed-30 Proteomic_ML
pipeline and create the final 2 x 4 CSF/plasma ROC and PR figure.

This script intentionally reruns ONLY the locked Proteomic_ML branch. It does
not rerun Age_Sex, Age_Sex_Proteomic_ML, cohort construction, QC, or any new
analysis. The rerun is necessary because the original output retained only
probabilities averaged across the 10 repeats, which cannot reproduce mean
repeat-specific ROC/PR curves or their variability ribbons.

Output: one high-resolution PNG only.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import RepeatedStratifiedKFold


# ---------------------------------------------------------------------------
# Locked source code and results
# ---------------------------------------------------------------------------

HERE = Path(__file__).resolve().parent
LOCKED_SCRIPT = HERE.parent / "09_machine_learning" / "PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_ML.py"
LOCKED_RESULTS_DIR = Path(
    "work/"
    "PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_INTERNAL_ML_20260926"
)
LOCKED_PERFORMANCE = (
    LOCKED_RESULTS_DIR / "PROJECT314_CSF_PLASMA_FIXED30_PERFORMANCE.csv"
)
OUTPUT_PNG = Path(
    "work/"
    "PROJECT314_CSF_PLASMA_FIXED30_PROTEOMIC_ML_ROC_PR.png"
)

COLORS = {"CSF": "#1F4E79", "Plasma": "#D97706"}
CONTRAST_TITLES = {
    "LRRK2_PD_vs_Healthy_Control": "LRRK2-PD vs\nHealthy controls",
    "LRRK2_PD_vs_Sporadic_PD": "LRRK2-PD vs\nSporadic PD",
    "LRRK2_Prodromal_vs_Healthy_Control": (
        "NMC-LRRK2 vs\nHealthy controls"
    ),
    "LRRK2_Prodromal_vs_LRRK2_PD": "NMC-LRRK2 vs\nLRRK2-PD",
}
GRID = np.linspace(0.0, 1.0, 301)
TOLERANCE = 1e-10


def load_locked_module():
    if not LOCKED_SCRIPT.exists():
        raise FileNotFoundError(f"Locked fixed-30 script not found: {LOCKED_SCRIPT}")
    spec = importlib.util.spec_from_file_location("locked_fixed30", LOCKED_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not import the locked fixed-30 script.")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def recover_repeat_predictions(
    locked,
    fluid: str,
    contrast_name: str,
    positive_group: str,
    negative_group: str,
    participants: pd.DataFrame,
    npx: np.ndarray,
    above_lod: np.ndarray,
) -> pd.DataFrame:
    """Exact locked Proteomic_ML rerun, retaining each repeat's OOF values."""
    selected_rows = participants["FINAL_GROUP"].isin(
        [positive_group, negative_group]
    ).to_numpy()
    d = participants.loc[selected_rows].copy().reset_index(drop=True)
    x = npx[selected_rows, :]
    lod = above_lod[selected_rows, :]
    y = (d["FINAL_GROUP"] == positive_group).astype(int).to_numpy()

    expected = locked.FLUIDS[fluid]["expected"]
    observed_positive = int(y.sum())
    observed_negative = int((y == 0).sum())
    if observed_positive != expected[positive_group]:
        raise RuntimeError(
            f"{fluid}, {contrast_name}: positive N={observed_positive}, "
            f"expected {expected[positive_group]}."
        )
    if observed_negative != expected[negative_group]:
        raise RuntimeError(
            f"{fluid}, {contrast_name}: negative N={observed_negative}, "
            f"expected {expected[negative_group]}."
        )

    splitter = RepeatedStratifiedKFold(
        n_splits=locked.N_SPLITS,
        n_repeats=locked.N_REPEATS,
        random_state=locked.CV_RANDOM_STATE,
    )
    repeat_probability = {
        repeat: np.full(len(d), np.nan, dtype=float)
        for repeat in range(1, locked.N_REPEATS + 1)
    }

    for split_index, (train_index, test_index) in enumerate(
        splitter.split(np.zeros(len(y)), y), start=1
    ):
        repeat = (split_index - 1) // locked.N_SPLITS + 1
        fold = (split_index - 1) % locked.N_SPLITS + 1
        seed = locked.CV_RANDOM_STATE * 1000 + split_index

        if np.intersect1d(train_index, test_index).size:
            raise RuntimeError("Participant overlap between training and test folds.")

        train_x, test_x, eligible = locked.prepare_fold(
            x[train_index, :],
            x[test_index, :],
            lod[train_index, :],
            y[train_index],
        )
        selected_local, _ = locked.fit_selector(train_x, y[train_index], seed)
        if len(selected_local) != locked.N_SELECTED_PROTEINS:
            raise RuntimeError("A fold did not select exactly 30 proteins.")

        model = locked.fit_random_forest(
            train_x[:, selected_local], y[train_index], seed
        )
        probability = locked.positive_probability(
            model, test_x[:, selected_local]
        )
        if not np.array_equal(np.asarray(model.classes_), np.array([0, 1])):
            raise RuntimeError(
                f"Unexpected model.classes_ in {fluid}, {contrast_name}, "
                f"repeat {repeat}, fold {fold}: {model.classes_!r}"
            )
        if np.isfinite(repeat_probability[repeat][test_index]).any():
            raise RuntimeError("A participant received duplicate OOF predictions.")
        repeat_probability[repeat][test_index] = probability

        print(
            f"{fluid} | {contrast_name} | split {split_index:02d}/50 | "
            f"eligible={len(eligible)} | selected=30",
            flush=True,
        )

    rows = []
    for repeat in range(1, locked.N_REPEATS + 1):
        probability = repeat_probability[repeat]
        if np.isnan(probability).any():
            raise RuntimeError(
                f"Missing OOF prediction in {fluid}, {contrast_name}, repeat {repeat}."
            )
        part = pd.DataFrame(
            {
                "fluid": fluid,
                "contrast": contrast_name,
                "repeat": repeat,
                "PATNO": d["PATNO"].astype(str),
                "OUTCOME": y,
                "OOF_probability": probability,
            }
        )
        rows.append(part)

    out = pd.concat(rows, ignore_index=True)
    counts = out.groupby(["repeat", "PATNO"], observed=True).size()
    if not counts.eq(1).all():
        raise RuntimeError("Each participant must have one OOF value per repeat.")
    return out


def repeat_metrics(predictions: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for repeat, d in predictions.groupby("repeat", sort=True):
        y = d["OUTCOME"].to_numpy(dtype=int)
        p = d["OOF_probability"].to_numpy(dtype=float)
        rows.append(
            {
                "repeat": int(repeat),
                "ROC_AUC": float(roc_auc_score(y, p)),
                "Average_Precision": float(average_precision_score(y, p)),
            }
        )
    return pd.DataFrame(rows)


def validate_against_locked(
    predictions: pd.DataFrame,
    locked_row: pd.Series,
    fluid: str,
    contrast: str,
) -> None:
    metrics = repeat_metrics(predictions)
    observed = {
        "mean_ROC_AUC_across_repeats": metrics["ROC_AUC"].mean(),
        "SD_ROC_AUC_across_repeats": metrics["ROC_AUC"].std(ddof=1),
        "mean_Average_Precision_across_repeats": metrics[
            "Average_Precision"
        ].mean(),
        "SD_Average_Precision_across_repeats": metrics[
            "Average_Precision"
        ].std(ddof=1),
    }
    for column, value in observed.items():
        target = float(locked_row[column])
        if not np.isclose(value, target, rtol=0.0, atol=TOLERANCE):
            raise RuntimeError(
                f"Locked validation failed for {fluid}, {contrast}, {column}: "
                f"recovered={value:.12f}, locked={target:.12f}."
            )

    expected_prevalence = float(locked_row["positive_class_prevalence"])
    observed_prevalence = float(
        predictions.loc[predictions["repeat"] == 1, "OUTCOME"].mean()
    )
    if not np.isclose(
        observed_prevalence, expected_prevalence, rtol=0.0, atol=TOLERANCE
    ):
        raise RuntimeError(
            f"Prevalence mismatch for {fluid}, {contrast}: "
            f"{observed_prevalence} vs {expected_prevalence}."
        )


def roc_summary(predictions: pd.DataFrame):
    curves = []
    for _, d in predictions.groupby("repeat", sort=True):
        fpr, tpr, _ = roc_curve(d["OUTCOME"], d["OOF_probability"])
        interpolated = np.interp(GRID, fpr, tpr)
        interpolated[0] = 0.0
        interpolated[-1] = 1.0
        curves.append(interpolated)
    curves = np.vstack(curves)
    return (
        curves.mean(axis=0),
        np.quantile(curves, 0.10, axis=0),
        np.quantile(curves, 0.90, axis=0),
    )


def pr_summary(predictions: pd.DataFrame):
    curves = []
    for _, d in predictions.groupby("repeat", sort=True):
        precision, recall, _ = precision_recall_curve(
            d["OUTCOME"], d["OOF_probability"]
        )
        # sklearn returns recall in descending order. Collapse duplicated recall
        # coordinates using the greatest precision before interpolation.
        curve = pd.DataFrame({"recall": recall, "precision": precision})
        curve = (
            curve.groupby("recall", as_index=False)["precision"]
            .max()
            .sort_values("recall")
        )
        interpolated = np.interp(
            GRID,
            curve["recall"].to_numpy(),
            curve["precision"].to_numpy(),
        )
        curves.append(interpolated)
    curves = np.vstack(curves)
    return (
        curves.mean(axis=0),
        np.quantile(curves, 0.10, axis=0),
        np.quantile(curves, 0.90, axis=0),
    )


def draw_figure(
    recovered: dict[tuple[str, str], pd.DataFrame],
    performance: pd.DataFrame,
    contrasts,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.5,
            "axes.titlesize": 8.5,
            "axes.labelsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 8,
            "axes.linewidth": 0.7,
        }
    )

    # Approximately 190 mm wide; sufficiently tall for two rows.
    fig, axes = plt.subplots(2, 4, figsize=(7.48, 4.45), dpi=600)
    panel_letters = list("ABCDEFGH")

    for column, (contrast, _, _) in enumerate(contrasts):
        roc_ax = axes[0, column]
        pr_ax = axes[1, column]
        roc_ax.set_title(CONTRAST_TITLES[contrast], pad=7, fontweight="bold")

        roc_ax.plot(
            [0, 1], [0, 1], linestyle="--", linewidth=0.7,
            color="#B8B8B8", zorder=0
        )

        for fluid in ("CSF", "Plasma"):
            d = recovered[(fluid, contrast)]
            locked_row = performance.loc[
                (performance["fluid"] == fluid)
                & (performance["contrast"] == contrast)
                & (performance["model"] == "Proteomic_ML")
            ].iloc[0]

            roc_mean, roc_low, roc_high = roc_summary(d)
            pr_mean, pr_low, pr_high = pr_summary(d)
            color = COLORS[fluid]

            roc_ax.fill_between(
                GRID, roc_low, roc_high, color=color, alpha=0.12,
                linewidth=0, zorder=1
            )
            roc_ax.plot(GRID, roc_mean, color=color, linewidth=1.45, zorder=2)

            pr_ax.fill_between(
                GRID, pr_low, pr_high, color=color, alpha=0.12,
                linewidth=0, zorder=1
            )
            pr_ax.plot(GRID, pr_mean, color=color, linewidth=1.45, zorder=2)
            prevalence = float(locked_row["positive_class_prevalence"])
            pr_ax.axhline(
                prevalence, color=color, linestyle="--", linewidth=0.65,
                alpha=0.65, zorder=0
            )

            # AUC/AP values are intentionally omitted from inside the panels so
            # the annotations cannot obscure any ROC or precision-recall curve.
            # The locked numerical results belong in the figure caption/table.

        for row, ax in enumerate((roc_ax, pr_ax)):
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_xticks([0, 0.5, 1.0])
            ax.set_yticks([0, 0.5, 1.0])
            ax.grid(False)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.text(
                -0.18, 1.07, panel_letters[row * 4 + column],
                transform=ax.transAxes, fontsize=9, fontweight="bold",
                ha="left", va="bottom"
            )

        roc_ax.set_xlabel("1 − Specificity")
        pr_ax.set_xlabel("Recall")
        if column == 0:
            roc_ax.set_ylabel("Sensitivity")
            pr_ax.set_ylabel("Precision")
        else:
            roc_ax.set_ylabel("")
            pr_ax.set_ylabel("")

    handles = [
        Line2D([0], [0], color=COLORS["CSF"], lw=1.8, label="CSF"),
        Line2D([0], [0], color=COLORS["Plasma"], lw=1.8, label="Plasma"),
    ]
    fig.legend(
        handles=handles, loc="upper center", ncol=2, frameon=False,
        bbox_to_anchor=(0.5, 1.01), handlelength=2.3, columnspacing=1.5
    )
    fig.subplots_adjust(
        left=0.075, right=0.995, bottom=0.105, top=0.87,
        wspace=0.34, hspace=0.40
    )
    fig.savefig(OUTPUT_PNG, dpi=600, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    locked = load_locked_module()
    if not LOCKED_PERFORMANCE.exists():
        raise FileNotFoundError(f"Locked performance file not found: {LOCKED_PERFORMANCE}")
    performance = pd.read_csv(LOCKED_PERFORMANCE)

    expected_keys = {
        (fluid, contrast)
        for fluid in locked.FLUIDS
        for contrast, _, _ in locked.CONTRASTS
    }
    locked_rows = performance.loc[performance["model"] == "Proteomic_ML"]
    observed_keys = set(zip(locked_rows["fluid"], locked_rows["contrast"]))
    if observed_keys != expected_keys:
        raise RuntimeError(
            "Locked performance table does not contain exactly the expected "
            "eight Proteomic_ML rows."
        )

    recovered: dict[tuple[str, str], pd.DataFrame] = {}
    for fluid, config in locked.FLUIDS.items():
        print(f"Loading locked {fluid} analysis-ready data...", flush=True)
        participants = locked.load_participants(fluid, config)
        assays = locked.load_assays(config)
        npx, above_lod = locked.load_values_matrix(
            fluid, config, participants, assays
        )

        for contrast, positive_group, negative_group in locked.CONTRASTS:
            predictions = recover_repeat_predictions(
                locked,
                fluid,
                contrast,
                positive_group,
                negative_group,
                participants,
                npx,
                above_lod,
            )
            locked_row = locked_rows.loc[
                (locked_rows["fluid"] == fluid)
                & (locked_rows["contrast"] == contrast)
            ].iloc[0]
            validate_against_locked(predictions, locked_row, fluid, contrast)
            recovered[(fluid, contrast)] = predictions
            print(
                f"Validated exact locked AUC/AP: {fluid} | {contrast}",
                flush=True,
            )

        del npx, above_lod

    draw_figure(recovered, performance, locked.CONTRASTS)
    print("Repeat-specific locked Proteomic_ML curves validated.")
    print(OUTPUT_PNG)


if __name__ == "__main__":
    main()
