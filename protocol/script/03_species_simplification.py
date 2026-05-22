#!/usr/bin/env python3

"""
Step05. Species-level simplification analysis

Purpose:
    This script tests whether centenarian gut microbiomes show species-level
    simplification compared with elderly controls.

Inputs:
    1. MetaPhlAn species-level joined table:
       merged_metaphlan_species.tsv

    2. Step04 QC manifest:
       combined_qc_metrics.tsv

Outputs:
    01_species_simplification/species_ecology_scores.tsv
    01_species_simplification/species_ecology_group_summary.tsv
    01_species_simplification/species_ecology_models.tsv
    01_species_simplification/species_ecology_topline.tsv
    01_species_simplification/top_species_by_group.tsv
    01_species_simplification/run_info.txt

Main metrics:
    SpeciesRichness
    ShannonDiversity
    EffectiveSpeciesNumber
    SimpsonDiversity
    Dominance
    Top5SpeciesFraction
    Top10SpeciesFraction
    SpeciesContractionScore

Models:
    Main:
        Score ~ Group

    QC-adjusted:
        Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)

Interpretation:
    The group coefficient is Centenarian minus Elderly.
    estimate < 0 means lower in centenarians.
    estimate > 0 means higher in centenarians.
"""

import argparse
import gzip
import os
import re
import sys
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def normalize_sample_name(x):
    x = str(x).strip()
    x = os.path.basename(x)

    m = re.search(r"(SRR[0-9]+)", x)
    if m:
        return m.group(1)

    suffixes = [
        ".tsv",
        ".txt",
        ".gz",
        "_profile",
        "_metaphlan",
        "_Abundance",
        "_species",
    ]

    changed = True
    while changed:
        changed = False
        for s in suffixes:
            if x.endswith(s):
                x = x[: -len(s)]
                changed = True

    return x


def read_header(path):
    with open_text(path) as f:
        for line in f:
            if line.strip():
                return line.rstrip("\n").split("\t")
    raise ValueError(f"Cannot read header from {path}")


def is_species_feature(feature):
    """
    MetaPhlAn species rows usually contain s__.
    Strain-level rows contain t__, and should be excluded.
    """
    feature = str(feature)
    return ("s__" in feature) and ("t__" not in feature)


def clean_species_name(feature):
    """
    Convert a full MetaPhlAn clade string to species name.

    Example:
        k__Bacteria|...|g__Faecalibacterium|s__Faecalibacterium_prausnitzii
    becomes:
        s__Faecalibacterium_prausnitzii
    """
    feature = str(feature)
    parts = feature.split("|")
    species_parts = [p for p in parts if p.startswith("s__")]
    if species_parts:
        return species_parts[-1]
    return feature


def zscore(series):
    x = pd.Series(series, dtype="float64")
    sd = x.std(ddof=0)
    if pd.isna(sd) or sd == 0:
        return pd.Series(0.0, index=x.index)
    return (x - x.mean()) / sd


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)

    valid = ~np.isnan(p)
    pv = p[valid]
    n = len(pv)

    if n == 0:
        return q

    order = np.argsort(pv)
    ranked = pv[order]
    q_ranked = ranked * n / (np.arange(n) + 1)
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q_ranked = np.minimum(q_ranked, 1.0)

    out = np.empty(n)
    out[order] = q_ranked
    q[valid] = out
    return q


def ols_hc3(y, X, coef_name, param_names):
    """
    Fit OLS and calculate HC3 robust standard error manually.

    y:
        pandas Series or 1d array

    X:
        pandas DataFrame or 2d array

    coef_name:
        parameter name to extract

    param_names:
        list of parameter names matching X columns
    """
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)

    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y = y[ok]
    X = X[ok]

    n = len(y)
    k = X.shape[1]

    if n <= k + 1:
        return {
            "n": n,
            "estimate": np.nan,
            "se_hc3": np.nan,
            "ci_low": np.nan,
            "ci_high": np.nan,
            "t": np.nan,
            "p": np.nan,
        }

    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    fitted = X @ beta
    resid = y - fitted

    H = X @ XtX_inv @ X.T
    h = np.clip(np.diag(H), 0, 0.999999)

    scaled_resid_sq = (resid / (1.0 - h)) ** 2
    meat = X.T @ (scaled_resid_sq[:, None] * X)
    cov_hc3 = XtX_inv @ meat @ XtX_inv

    se = np.sqrt(np.diag(cov_hc3))

    idx = param_names.index(coef_name)
    estimate = beta[idx]
    se_i = se[idx]
    tval = estimate / se_i if se_i > 0 else np.nan
    df = n - k
    p = 2 * stats.t.sf(np.abs(tval), df=df) if np.isfinite(tval) else np.nan
    tcrit = stats.t.ppf(0.975, df=df)

    return {
        "n": n,
        "estimate": estimate,
        "se_hc3": se_i,
        "ci_low": estimate - tcrit * se_i,
        "ci_high": estimate + tcrit * se_i,
        "t": tval,
        "p": p,
    }


def group_summary(df, metrics):
    rows = []

    for metric in metrics:
        for group, sub in df.groupby("group"):
            x = pd.to_numeric(sub[metric], errors="coerce").dropna()

            if len(x) == 0:
                rows.append({
                    "metric": metric,
                    "group": group,
                    "n": 0,
                    "mean": np.nan,
                    "sd": np.nan,
                    "median": np.nan,
                    "q1": np.nan,
                    "q3": np.nan,
                    "min": np.nan,
                    "max": np.nan,
                })
                continue

            rows.append({
                "metric": metric,
                "group": group,
                "n": len(x),
                "mean": x.mean(),
                "sd": x.std(ddof=1),
                "median": x.median(),
                "q1": x.quantile(0.25),
                "q3": x.quantile(0.75),
                "min": x.min(),
                "max": x.max(),
            })

    return pd.DataFrame(rows)


def fit_models(df, metrics):
    rows = []

    for metric in metrics:
        dat = df[["sample_id", "group", metric, "log1p_GeneFamily_UNMAPPED_CPM"]].copy()
        dat[metric] = pd.to_numeric(dat[metric], errors="coerce")
        dat["Centenarian"] = (dat["group"] == "Centenarian").astype(float)

        # Main model: Score ~ Group
        main_dat = dat[["Centenarian", metric]].dropna()
        X_main = pd.DataFrame({
            "Intercept": np.ones(main_dat.shape[0]),
            "Centenarian": main_dat["Centenarian"].values,
        })

        main_res = ols_hc3(
            y=main_dat[metric].values,
            X=X_main.values,
            coef_name="Centenarian",
            param_names=["Intercept", "Centenarian"],
        )

        rows.append({
            "metric": metric,
            "model": "main__Score~Group",
            "term": "Centenarian_vs_Elderly",
            **main_res,
        })

        # QC-adjusted model: Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)
        adj_dat = dat[["Centenarian", "log1p_GeneFamily_UNMAPPED_CPM", metric]].dropna()
        if adj_dat.shape[0] > 0 and adj_dat["log1p_GeneFamily_UNMAPPED_CPM"].notna().sum() > 0:
            X_adj = pd.DataFrame({
                "Intercept": np.ones(adj_dat.shape[0]),
                "Centenarian": adj_dat["Centenarian"].values,
                "log1p_GeneFamily_UNMAPPED_CPM": adj_dat["log1p_GeneFamily_UNMAPPED_CPM"].values,
            })

            adj_res = ols_hc3(
                y=adj_dat[metric].values,
                X=X_adj.values,
                coef_name="Centenarian",
                param_names=[
                    "Intercept",
                    "Centenarian",
                    "log1p_GeneFamily_UNMAPPED_CPM",
                ],
            )

            rows.append({
                "metric": metric,
                "model": "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM",
                "term": "Centenarian_vs_Elderly",
                **adj_res,
            })

    out = pd.DataFrame(rows)

    if not out.empty:
        for model_name in out["model"].unique():
            mask = out["model"] == model_name
            out.loc[mask, "q"] = bh_fdr(out.loc[mask, "p"].values)

        out["direction"] = np.where(
            out["estimate"] > 0,
            "higher_in_centenarian",
            np.where(out["estimate"] < 0, "lower_in_centenarian", "no_difference"),
        )

    return out


def read_metaphlan_species_table(path, locked_samples):
    header = read_header(path)
    feature_col = header[0]
    raw_sample_cols = header[1:]
    raw_to_sample = {c: normalize_sample_name(c) for c in raw_sample_cols}

    wanted_raw = [c for c in raw_sample_cols if raw_to_sample[c] in locked_samples]
    if not wanted_raw:
        raise ValueError("No matching sample columns found in MetaPhlAn table.")

    usecols = [feature_col] + wanted_raw

    df = pd.read_csv(path, sep="\t", usecols=usecols, low_memory=False)
    df = df.rename(columns={feature_col: "feature"})

    df = df[df["feature"].map(is_species_feature)].copy()
    df["species"] = df["feature"].map(clean_species_name)

    value_df = df[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    value_df.columns = [raw_to_sample[c] for c in wanted_raw]

    # If duplicate normalized sample columns exist, collapse by first occurrence.
    value_df = value_df.T.groupby(level=0).first().T

    # If duplicate species rows exist, sum them.
    value_df.insert(0, "species", df["species"].values)
    value_df = value_df.groupby("species", as_index=True).sum()

    # Reorder columns to locked sample order.
    value_df = value_df[[s for s in locked_samples if s in value_df.columns]]

    return value_df


def calculate_species_metrics(species_abund, presence_threshold):
    """
    species_abund:
        rows = species
        columns = samples
        values = relative abundance, usually percentage from MetaPhlAn

    presence_threshold:
        raw abundance threshold for considering species detected.
        Default 0.0 means any positive MetaPhlAn abundance.
    """
    samples = species_abund.columns.tolist()
    rows = []

    for sample in samples:
        x_raw = pd.to_numeric(species_abund[sample], errors="coerce").fillna(0.0)
        x_raw = x_raw[x_raw > presence_threshold]

        richness = int(x_raw.shape[0])

        if richness == 0 or x_raw.sum() <= 0:
            rows.append({
                "sample_id": sample,
                "SpeciesRichness": 0,
                "ShannonDiversity": 0.0,
                "EffectiveSpeciesNumber": 0.0,
                "SimpsonDiversity": 0.0,
                "Dominance": np.nan,
                "Top5SpeciesFraction": np.nan,
                "Top10SpeciesFraction": np.nan,
                "TotalSpeciesRelativeAbundanceRaw": 0.0,
            })
            continue

        p = x_raw / x_raw.sum()
        p = p[p > 0].sort_values(ascending=False)

        shannon = -np.sum(p * np.log(p))
        effective = np.exp(shannon)
        simpson = 1.0 - np.sum(p ** 2)
        dominance = p.iloc[0]
        top5 = p.iloc[:5].sum()
        top10 = p.iloc[:10].sum()

        rows.append({
            "sample_id": sample,
            "SpeciesRichness": richness,
            "ShannonDiversity": shannon,
            "EffectiveSpeciesNumber": effective,
            "SimpsonDiversity": simpson,
            "Dominance": dominance,
            "Top5SpeciesFraction": top5,
            "Top10SpeciesFraction": top10,
            "TotalSpeciesRelativeAbundanceRaw": x_raw.sum(),
        })

    out = pd.DataFrame(rows)

    out["SpeciesContractionScore"] = (
        zscore(out["Dominance"])
        + zscore(out["Top5SpeciesFraction"])
        - zscore(out["SpeciesRichness"])
        - zscore(out["EffectiveSpeciesNumber"])
    )

    return out


def top_species_by_group(species_abund, metadata, top_n=50):
    """
    Create a table of top species by mean relative abundance in each group.
    """
    md = metadata[["sample_id", "group"]].copy()
    samples_by_group = {
        g: md.loc[md["group"] == g, "sample_id"].tolist()
        for g in sorted(md["group"].unique())
    }

    rows = []
    for group, samples in samples_by_group.items():
        samples = [s for s in samples if s in species_abund.columns]
        if not samples:
            continue

        mean_abund = species_abund[samples].mean(axis=1).sort_values(ascending=False)
        detected_fraction = (species_abund[samples] > 0).mean(axis=1)

        for rank, species in enumerate(mean_abund.head(top_n).index, start=1):
            rows.append({
                "group": group,
                "rank": rank,
                "species": species,
                "mean_raw_relative_abundance": mean_abund.loc[species],
                "detected_fraction": detected_fraction.loc[species],
            })

    return pd.DataFrame(rows)


def make_plots(scores, outdir):
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return

    plot_dir = os.path.join(outdir, "figures")
    os.makedirs(plot_dir, exist_ok=True)

    metrics = [
        "SpeciesRichness",
        "EffectiveSpeciesNumber",
        "Dominance",
        "Top5SpeciesFraction",
        "SpeciesContractionScore",
    ]

    for metric in metrics:
        if metric not in scores.columns:
            continue

        data = [
            scores.loc[scores["group"] == "Elderly", metric].dropna().values,
            scores.loc[scores["group"] == "Centenarian", metric].dropna().values,
        ]

        plt.figure(figsize=(4, 4))
        plt.boxplot(data, labels=["Elderly", "Centenarian"], showfliers=False)

        x_positions = [1, 2]
        for x, vals in zip(x_positions, data):
            if len(vals) > 0:
                jitter = np.random.default_rng(2026).normal(0, 0.04, size=len(vals))
                plt.scatter(np.full(len(vals), x) + jitter, vals, s=8, alpha=0.6)

        plt.ylabel(metric)
        plt.title(metric)
        plt.tight_layout()
        plt.savefig(os.path.join(plot_dir, f"{metric}.boxplot.pdf"))
        plt.savefig(os.path.join(plot_dir, f"{metric}.boxplot.png"), dpi=300)
        plt.close()


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--metaphlan", required=True)
    parser.add_argument("--qc-manifest", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument(
        "--presence-threshold",
        type=float,
        default=0.0,
        help="Raw MetaPhlAn abundance threshold for counting a species as detected.",
    )

    parser.add_argument(
        "--make-plots",
        action="store_true",
        help="Generate simple boxplots for key species ecology metrics.",
    )

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "01_species_simplification")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"Presence threshold: {args.presence_threshold}")

    # -------------------------------------------------------------------------
    # 1. Load Step04 QC manifest
    # -------------------------------------------------------------------------
    qc = pd.read_csv(args.qc_manifest, sep="\t")

    required_cols = {"sample_id", "group"}
    missing = required_cols - set(qc.columns)
    if missing:
        raise ValueError(f"Missing required columns in QC manifest: {missing}")

    if "log1p_GeneFamily_UNMAPPED_CPM" not in qc.columns:
        if "GeneFamily_UNMAPPED_CPM" not in qc.columns:
            raise ValueError(
                "QC manifest must contain either log1p_GeneFamily_UNMAPPED_CPM "
                "or GeneFamily_UNMAPPED_CPM."
            )
        qc["log1p_GeneFamily_UNMAPPED_CPM"] = np.log1p(
            pd.to_numeric(qc["GeneFamily_UNMAPPED_CPM"], errors="coerce")
        )

    qc["sample_id"] = qc["sample_id"].map(normalize_sample_name)
    locked_samples = qc["sample_id"].tolist()

    # -------------------------------------------------------------------------
    # 2. Load species table
    # -------------------------------------------------------------------------
    species_abund = read_metaphlan_species_table(args.metaphlan, locked_samples)

    # -------------------------------------------------------------------------
    # 3. Calculate species ecology metrics
    # -------------------------------------------------------------------------
    metrics = calculate_species_metrics(
        species_abund=species_abund,
        presence_threshold=args.presence_threshold,
    )

    scores = qc.merge(metrics, on="sample_id", how="left")

    # Keep group order interpretable.
    scores["group"] = pd.Categorical(
        scores["group"],
        categories=["Elderly", "Centenarian"],
        ordered=True,
    )
    scores = scores.sort_values(["group", "sample_id"])

    # -------------------------------------------------------------------------
    # 4. Group summaries and models
    # -------------------------------------------------------------------------
    metric_cols = [
        "SpeciesRichness",
        "ShannonDiversity",
        "EffectiveSpeciesNumber",
        "SimpsonDiversity",
        "Dominance",
        "Top5SpeciesFraction",
        "Top10SpeciesFraction",
        "SpeciesContractionScore",
    ]

    summary = group_summary(scores, metric_cols)
    models = fit_models(scores, metric_cols)

    # Topline table: focus on the main story metrics.
    topline_metrics = [
        "SpeciesRichness",
        "EffectiveSpeciesNumber",
        "Dominance",
        "Top5SpeciesFraction",
        "SpeciesContractionScore",
    ]
    topline = models[models["metric"].isin(topline_metrics)].copy()

    # -------------------------------------------------------------------------
    # 5. Top species by group
    # -------------------------------------------------------------------------
    top_species = top_species_by_group(species_abund, scores, top_n=50)

    # -------------------------------------------------------------------------
    # 6. Save outputs
    # -------------------------------------------------------------------------
    scores.to_csv(
        os.path.join(outdir, "species_ecology_scores.tsv"),
        sep="\t",
        index=False,
    )

    summary.to_csv(
        os.path.join(outdir, "species_ecology_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    models.to_csv(
        os.path.join(outdir, "species_ecology_models.tsv"),
        sep="\t",
        index=False,
    )

    topline.to_csv(
        os.path.join(outdir, "species_ecology_topline.tsv"),
        sep="\t",
        index=False,
    )

    top_species.to_csv(
        os.path.join(outdir, "top_species_by_group.tsv"),
        sep="\t",
        index=False,
    )

    if args.make_plots:
        make_plots(scores, outdir)

    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N locked samples: {len(locked_samples)}")
    run_info.append(f"N species rows: {species_abund.shape[0]}")
    run_info.append(f"N samples in species table after matching: {species_abund.shape[1]}")
    run_info.append("Group counts:")
    for group, n in scores["group"].value_counts().items():
        run_info.append(f"  {group}: {n}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step05] Done.", file=sys.stderr)
    print(f"[Step05] Output directory: {outdir}", file=sys.stderr)
    print(scores["group"].value_counts().to_string(), file=sys.stderr)


if __name__ == "__main__":
    main()