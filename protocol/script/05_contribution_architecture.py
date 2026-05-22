#!/usr/bin/env python3

"""
Step07. Species-pathway contribution architecture analysis

Purpose:
    Test whether centenarian microbiomes show functional streamlining at the
    pathway contribution-architecture level.

Scientific question:
    After observing reduced species richness in centenarians, do individual
    pathways become supported by fewer contributor species and more dominant
    top contributors?

Main metrics:
    For each sample-pathway:
        ContributorRichness
        FRI = 1 - sum(p_i^2)
        TopContributorFraction
        AttributedFraction

    For each sample:
        MeanContributorRichness
        MeanFRI
        MeanTopContributorFraction
        FunctionalStreamliningScore
        NPathwaysWithContributionMetrics

Interpretation:
    Functional streamlining is supported if centenarians show:
        MeanContributorRichness lower
        MeanFRI lower
        MeanTopContributorFraction higher
        FunctionalStreamliningScore higher

Inputs:
    1. Step04 QC manifest:
       combined_qc_metrics.tsv

    2. Step06 global pathway universe:
       global_pathway_universe.tsv

    3. HUMAnN pathway abundance CPM unstratified:
       all_samples_pathabundance_cpm_unstratified.tsv

    4. HUMAnN pathway abundance CPM stratified:
       all_samples_pathabundance_cpm_stratified.tsv

    5. HUMAnN pathcoverage:
       all_samples_pathcoverage.tsv

Outputs:
    03_contribution_architecture/
        effective_species_pathway_edges.tsv
        sample_pathway_contribution_metrics.tsv
        sample_pathway_attributed_fraction.tsv
        sample_contribution_architecture_summary_by_attr_threshold.tsv
        contribution_architecture_sample_models_by_attr_threshold.tsv
        pathway_contribution_models_by_attr_threshold.tsv
        contribution_architecture_threshold_summary.tsv
        run_info.txt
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


TECHNICAL_ROWS = {"UNMAPPED", "UNINTEGRATED", "UNGROUPED"}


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
        "_pathabundance_cpm_stratified",
        "_pathabundance_cpm_unstratified",
        "_pathabundance_cpm",
        "_pathabundance",
        "_pathcoverage",
        "_genefamilies_cpm",
        "_genefamilies",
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


def parse_stratified_feature(feature):
    """
    HUMAnN stratified pathway rows usually look like:
        PWY-XXXX: pathway name|g__Genus.s__species

    Returns:
        pathway, contributor
    """
    feature = str(feature)
    if "|" not in feature:
        return None, None
    pathway, contributor = feature.split("|", 1)
    return pathway.strip(), contributor.strip()


def parse_thresholds(x):
    vals = []
    for part in str(x).split(","):
        part = part.strip()
        if part:
            vals.append(float(part))
    return vals


def zscore(x):
    x = pd.Series(x, dtype="float64")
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


def read_humann_matrix(path, locked_samples, selected_features=None, agg="sum"):
    """
    Read a HUMAnN joined matrix.

    rows = features
    columns = normalized sample IDs
    """
    header = read_header(path)
    feature_col = header[0]
    raw_sample_cols = header[1:]
    raw_to_sample = {c: normalize_sample_name(c) for c in raw_sample_cols}

    wanted_raw = [c for c in raw_sample_cols if raw_to_sample[c] in locked_samples]
    if not wanted_raw:
        raise ValueError(f"No matching sample columns found in {path}")

    usecols = [feature_col] + wanted_raw
    df = pd.read_csv(path, sep="\t", usecols=usecols, low_memory=False)
    df = df.rename(columns={feature_col: "feature"})
    df["feature"] = df["feature"].astype(str)

    if selected_features is not None:
        selected_features = set(selected_features)
        df = df[df["feature"].isin(selected_features)].copy()

    values = df[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    values.columns = [raw_to_sample[c] for c in wanted_raw]

    values = values.T.groupby(level=0).first().T
    values.insert(0, "feature", df["feature"].values)

    if agg == "max":
        values = values.groupby("feature", as_index=True).max()
    else:
        values = values.groupby("feature", as_index=True).sum()

    ordered_cols = [s for s in locked_samples if s in values.columns]
    values = values[ordered_cols]

    return values


def scan_stratified_for_attribution_and_abs_threshold(
    path_strat,
    locked_samples,
    universe_features,
    chunksize,
):
    """
    First pass through stratified pathway table.

    Calculates:
        1. total attributed stratified abundance per sample-pathway
        2. global nonzero stratified CPM distribution for absolute threshold
    """
    header = read_header(path_strat)
    feature_col = header[0]
    raw_sample_cols = header[1:]
    raw_to_sample = {c: normalize_sample_name(c) for c in raw_sample_cols}
    wanted_raw = [c for c in raw_sample_cols if raw_to_sample[c] in locked_samples]
    wanted_samples = [raw_to_sample[c] for c in wanted_raw]

    usecols = [feature_col] + wanted_raw

    universe_set = set(universe_features)
    attributed = pd.DataFrame(
        0.0,
        index=list(universe_features),
        columns=locked_samples,
        dtype="float64",
    )

    nonzero_values = []

    for chunk in pd.read_csv(
        path_strat,
        sep="\t",
        usecols=usecols,
        chunksize=chunksize,
        low_memory=False,
    ):
        chunk = chunk.rename(columns={feature_col: "feature"})
        chunk["feature"] = chunk["feature"].astype(str)

        parsed = chunk["feature"].map(parse_stratified_feature)
        chunk["pathway"] = [p[0] for p in parsed]
        chunk["contributor"] = [p[1] for p in parsed]

        chunk = chunk[
            chunk["pathway"].notna()
            & chunk["contributor"].notna()
            & chunk["pathway"].isin(universe_set)
        ].copy()

        if chunk.empty:
            continue

        data = chunk[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        data.columns = wanted_samples

        # Attributed abundance is the sum of all stratified contributions,
        # before effective-edge filtering.
        tmp = pd.concat([chunk[["pathway"]].reset_index(drop=True), data.reset_index(drop=True)], axis=1)
        sums = tmp.groupby("pathway")[wanted_samples].sum()

        for pathway in sums.index:
            attributed.loc[pathway, sums.columns] += sums.loc[pathway].values

        arr = data.values
        nz = arr[arr > 0]
        if nz.size > 0:
            nonzero_values.append(nz.astype("float64"))

    if nonzero_values:
        nonzero_values = np.concatenate(nonzero_values)
    else:
        nonzero_values = np.array([], dtype="float64")

    return attributed, nonzero_values


def choose_absolute_threshold(nonzero_values, mode):
    if mode == "none":
        return 0.0

    if nonzero_values.size == 0:
        return 0.0

    if mode == "p1":
        return float(np.percentile(nonzero_values, 1))

    if mode == "p5":
        return float(np.percentile(nonzero_values, 5))

    try:
        return float(mode)
    except Exception:
        raise ValueError(
            f"Invalid absolute threshold mode: {mode}. Use none, p1, p5 or a numeric value."
        )


def build_effective_edges(
    path_strat,
    locked_samples,
    universe_features,
    unstrat,
    coverage,
    attributed_fraction,
    relative_threshold,
    absolute_threshold,
    coverage_threshold,
    chunksize,
):
    """
    Build effective species-pathway edges.

    Effective edge:
        pathway in universe
        sample-level pathcoverage >= coverage_threshold
        unstratified pathway CPM > 0
        stratified contributor CPM > absolute_threshold
        stratified contributor CPM / unstratified pathway CPM >= relative_threshold
    """
    header = read_header(path_strat)
    feature_col = header[0]
    raw_sample_cols = header[1:]
    raw_to_sample = {c: normalize_sample_name(c) for c in raw_sample_cols}
    wanted_raw = [c for c in raw_sample_cols if raw_to_sample[c] in locked_samples]
    wanted_samples = [raw_to_sample[c] for c in wanted_raw]

    usecols = [feature_col] + wanted_raw
    universe_set = set(universe_features)

    # Ensure matrix ordering.
    unstrat = unstrat.loc[universe_features, locked_samples]
    coverage = coverage.loc[universe_features, locked_samples]
    attributed_fraction = attributed_fraction.loc[universe_features, locked_samples]

    eligible = (unstrat > 0) & (coverage >= coverage_threshold)

    edge_chunks = []

    for chunk in pd.read_csv(
        path_strat,
        sep="\t",
        usecols=usecols,
        chunksize=chunksize,
        low_memory=False,
    ):
        chunk = chunk.rename(columns={feature_col: "feature"})
        chunk["feature"] = chunk["feature"].astype(str)

        parsed = chunk["feature"].map(parse_stratified_feature)
        chunk["pathway"] = [p[0] for p in parsed]
        chunk["contributor"] = [p[1] for p in parsed]

        chunk = chunk[
            chunk["pathway"].notna()
            & chunk["contributor"].notna()
            & chunk["pathway"].isin(universe_set)
        ].copy()

        if chunk.empty:
            continue

        data = chunk[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        data.columns = wanted_samples

        rows = []

        for i, row in chunk[["pathway", "contributor"]].reset_index(drop=True).iterrows():
            pathway = row["pathway"]
            contributor = row["contributor"]

            vals = data.iloc[i].values.astype("float64")

            total = unstrat.loc[pathway, wanted_samples].values.astype("float64")
            cov = coverage.loc[pathway, wanted_samples].values.astype("float64")
            attr = attributed_fraction.loc[pathway, wanted_samples].values.astype("float64")
            elig = eligible.loc[pathway, wanted_samples].values.astype(bool)

            with np.errstate(divide="ignore", invalid="ignore"):
                rel_to_unstrat = np.where(total > 0, vals / total, np.nan)

            mask = (
                elig
                & np.isfinite(vals)
                & (vals > absolute_threshold)
                & np.isfinite(rel_to_unstrat)
                & (rel_to_unstrat >= relative_threshold)
            )

            idx = np.where(mask)[0]
            if idx.size == 0:
                continue

            rows.append(pd.DataFrame({
                "sample_id": np.array(wanted_samples)[idx],
                "pathway": pathway,
                "contributor": contributor,
                "stratified_cpm": vals[idx],
                "unstratified_pathway_cpm": total[idx],
                "pathcoverage": cov[idx],
                "relative_to_unstratified": rel_to_unstrat[idx],
                "attributed_fraction": attr[idx],
            }))

        if rows:
            edge_chunks.append(pd.concat(rows, ignore_index=True))

    if edge_chunks:
        edges = pd.concat(edge_chunks, ignore_index=True)
    else:
        edges = pd.DataFrame(columns=[
            "sample_id",
            "pathway",
            "contributor",
            "stratified_cpm",
            "unstratified_pathway_cpm",
            "pathcoverage",
            "relative_to_unstratified",
            "attributed_fraction",
        ])

    return edges


def compute_sample_pathway_metrics(edges):
    """
    Compute contribution architecture metrics per sample-pathway.
    """
    if edges.empty:
        return pd.DataFrame(columns=[
            "sample_id",
            "pathway",
            "ContributorRichness",
            "FRI",
            "TopContributorFraction",
            "EffectiveContributionCPM",
        ])

    rows = []

    for (sample, pathway), sub in edges.groupby(["sample_id", "pathway"], sort=False):
        contrib = pd.to_numeric(sub["stratified_cpm"], errors="coerce").fillna(0.0)
        contrib = contrib[contrib > 0]

        if contrib.empty:
            continue

        total_effective = contrib.sum()
        p = contrib / total_effective

        fri = 1.0 - np.sum(p ** 2)
        top = p.max()

        rows.append({
            "sample_id": sample,
            "pathway": pathway,
            "ContributorRichness": int(contrib.shape[0]),
            "FRI": float(fri),
            "TopContributorFraction": float(top),
            "EffectiveContributionCPM": float(total_effective),
        })

    return pd.DataFrame(rows)


def make_attributed_fraction_long(attributed_sum, unstrat, coverage, locked_samples, universe_features):
    rows = []

    attributed_sum = attributed_sum.loc[universe_features, locked_samples]
    unstrat = unstrat.loc[universe_features, locked_samples]
    coverage = coverage.loc[universe_features, locked_samples]

    for pathway in universe_features:
        attr_sum = attributed_sum.loc[pathway]
        total = unstrat.loc[pathway]
        cov = coverage.loc[pathway]

        with np.errstate(divide="ignore", invalid="ignore"):
            attr_frac = np.where(total.values > 0, attr_sum.values / total.values, np.nan)

        rows.append(pd.DataFrame({
            "sample_id": locked_samples,
            "pathway": pathway,
            "AttributedCPMSum": attr_sum.values.astype("float64"),
            "UnstratifiedPathwayCPM": total.values.astype("float64"),
            "PathCoverage": cov.values.astype("float64"),
            "AttributedFraction": attr_frac.astype("float64"),
        }))

    return pd.concat(rows, ignore_index=True)


def summarize_by_sample(sample_pathway, qc, attr_thresholds):
    all_summaries = []

    for thr in attr_thresholds:
        sub = sample_pathway[
            sample_pathway["AttributedFraction"].notna()
            & (sample_pathway["AttributedFraction"] >= thr)
        ].copy()

        if sub.empty:
            summary = qc[["sample_id", "group", "GeneFamily_UNMAPPED_CPM", "log1p_GeneFamily_UNMAPPED_CPM"]].copy()
            summary["attr_threshold"] = thr
            summary["NPathwaysWithContributionMetrics"] = 0
            summary["MeanContributorRichness"] = np.nan
            summary["MeanFRI"] = np.nan
            summary["MeanTopContributorFraction"] = np.nan
            summary["MeanAttributedFraction"] = np.nan
            summary["MeanEffectiveContributionCPM"] = np.nan
            summary["MeanUnstratifiedPathwayCPM"] = np.nan
            summary["MeanPathCoverage"] = np.nan
        else:
            summary = (
                sub.groupby("sample_id", as_index=False)
                .agg(
                    NPathwaysWithContributionMetrics=("pathway", "nunique"),
                    MeanContributorRichness=("ContributorRichness", "mean"),
                    MeanFRI=("FRI", "mean"),
                    MeanTopContributorFraction=("TopContributorFraction", "mean"),
                    MeanAttributedFraction=("AttributedFraction", "mean"),
                    MeanEffectiveContributionCPM=("EffectiveContributionCPM", "mean"),
                    MeanUnstratifiedPathwayCPM=("UnstratifiedPathwayCPM", "mean"),
                    MeanPathCoverage=("PathCoverage", "mean"),
                )
            )

            keep_cols = [
                "sample_id",
                "group",
                "GeneFamily_UNMAPPED_CPM",
                "log1p_GeneFamily_UNMAPPED_CPM",
            ]
            keep_cols = [c for c in keep_cols if c in qc.columns]

            summary = qc[keep_cols].merge(summary, on="sample_id", how="left")
            summary["attr_threshold"] = thr
            summary["NPathwaysWithContributionMetrics"] = summary["NPathwaysWithContributionMetrics"].fillna(0).astype(int)

        # FunctionalStreamliningScore:
        # higher TopContributorFraction
        # lower FRI
        # lower ContributorRichness
        summary["FunctionalStreamliningScore"] = (
            zscore(summary["MeanTopContributorFraction"])
            - zscore(summary["MeanFRI"])
            - zscore(summary["MeanContributorRichness"])
        )

        all_summaries.append(summary)

    return pd.concat(all_summaries, ignore_index=True)


def fit_sample_models(sample_summary, metrics):
    rows = []

    for thr, df_thr in sample_summary.groupby("attr_threshold"):
        for metric in metrics:
            dat = df_thr[[
                "sample_id",
                "group",
                metric,
                "log1p_GeneFamily_UNMAPPED_CPM",
            ]].copy()

            dat[metric] = pd.to_numeric(dat[metric], errors="coerce")
            dat["Centenarian"] = (dat["group"] == "Centenarian").astype(float)

            # Main model: Score ~ Group
            main_dat = dat[["Centenarian", metric]].dropna()
            if main_dat.shape[0] > 0:
                X = pd.DataFrame({
                    "Intercept": np.ones(main_dat.shape[0]),
                    "Centenarian": main_dat["Centenarian"].values,
                })

                res = ols_hc3(
                    main_dat[metric].values,
                    X.values,
                    "Centenarian",
                    ["Intercept", "Centenarian"],
                )

                rows.append({
                    "attr_threshold": thr,
                    "metric": metric,
                    "model": "main__Score~Group",
                    "term": "Centenarian_vs_Elderly",
                    **res,
                })

            # Adjusted model
            adj_dat = dat[[
                "Centenarian",
                "log1p_GeneFamily_UNMAPPED_CPM",
                metric,
            ]].dropna()

            if adj_dat.shape[0] > 0:
                X = pd.DataFrame({
                    "Intercept": np.ones(adj_dat.shape[0]),
                    "Centenarian": adj_dat["Centenarian"].values,
                    "log1p_GeneFamily_UNMAPPED_CPM": adj_dat["log1p_GeneFamily_UNMAPPED_CPM"].values,
                })

                res = ols_hc3(
                    adj_dat[metric].values,
                    X.values,
                    "Centenarian",
                    ["Intercept", "Centenarian", "log1p_GeneFamily_UNMAPPED_CPM"],
                )

                rows.append({
                    "attr_threshold": thr,
                    "metric": metric,
                    "model": "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM",
                    "term": "Centenarian_vs_Elderly",
                    **res,
                })

    out = pd.DataFrame(rows)

    if not out.empty:
        out["direction"] = np.where(
            out["estimate"] > 0,
            "higher_in_centenarian",
            np.where(out["estimate"] < 0, "lower_in_centenarian", "no_difference"),
        )

        for (thr, model), idx in out.groupby(["attr_threshold", "model"]).groups.items():
            out.loc[idx, "q"] = bh_fdr(out.loc[idx, "p"].values)

    return out


def fit_pathway_models(sample_pathway, qc, attr_thresholds, min_n=30):
    """
    Pathway-level exploratory models.

    For each pathway and each metric, compare Centenarian vs Elderly across samples.
    """
    metrics = [
        "ContributorRichness",
        "FRI",
        "TopContributorFraction",
        "AttributedFraction",
    ]

    keep_cols = [
        "sample_id",
        "group",
        "log1p_GeneFamily_UNMAPPED_CPM",
    ]
    keep_cols = [c for c in keep_cols if c in qc.columns]

    rows = []

    for thr in attr_thresholds:
        sub = sample_pathway[
            sample_pathway["AttributedFraction"].notna()
            & (sample_pathway["AttributedFraction"] >= thr)
        ].copy()

        sub = sub.merge(qc[keep_cols], on="sample_id", how="left")

        for pathway, df_p in sub.groupby("pathway"):
            for metric in metrics:
                dat = df_p[["sample_id", "group", metric, "log1p_GeneFamily_UNMAPPED_CPM"]].copy()
                dat[metric] = pd.to_numeric(dat[metric], errors="coerce")
                dat = dat.dropna(subset=["group", metric])

                if dat.shape[0] < min_n:
                    continue

                dat["Centenarian"] = (dat["group"] == "Centenarian").astype(float)

                X = pd.DataFrame({
                    "Intercept": np.ones(dat.shape[0]),
                    "Centenarian": dat["Centenarian"].values,
                })

                res = ols_hc3(
                    dat[metric].values,
                    X.values,
                    "Centenarian",
                    ["Intercept", "Centenarian"],
                )

                rows.append({
                    "attr_threshold": thr,
                    "pathway": pathway,
                    "metric": metric,
                    "model": "main__Score~Group",
                    "term": "Centenarian_vs_Elderly",
                    **res,
                })

                adj_dat = dat.dropna(subset=["log1p_GeneFamily_UNMAPPED_CPM"])
                if adj_dat.shape[0] >= min_n:
                    X_adj = pd.DataFrame({
                        "Intercept": np.ones(adj_dat.shape[0]),
                        "Centenarian": adj_dat["Centenarian"].values,
                        "log1p_GeneFamily_UNMAPPED_CPM": adj_dat["log1p_GeneFamily_UNMAPPED_CPM"].values,
                    })

                    res_adj = ols_hc3(
                        adj_dat[metric].values,
                        X_adj.values,
                        "Centenarian",
                        ["Intercept", "Centenarian", "log1p_GeneFamily_UNMAPPED_CPM"],
                    )

                    rows.append({
                        "attr_threshold": thr,
                        "pathway": pathway,
                        "metric": metric,
                        "model": "adjusted__Score~Group+log1p_GeneFamily_UNMAPPED_CPM",
                        "term": "Centenarian_vs_Elderly",
                        **res_adj,
                    })

    out = pd.DataFrame(rows)

    if not out.empty:
        out["direction"] = np.where(
            out["estimate"] > 0,
            "higher_in_centenarian",
            np.where(out["estimate"] < 0, "lower_in_centenarian", "no_difference"),
        )

        for (thr, metric, model), idx in out.groupby(["attr_threshold", "metric", "model"]).groups.items():
            out.loc[idx, "q"] = bh_fdr(out.loc[idx, "p"].values)

    return out


def make_threshold_summary(sample_models):
    key_metrics = [
        "MeanContributorRichness",
        "MeanFRI",
        "MeanTopContributorFraction",
        "FunctionalStreamliningScore",
        "NPathwaysWithContributionMetrics",
        "MeanAttributedFraction",
    ]

    out = sample_models[
        sample_models["metric"].isin(key_metrics)
    ].copy()

    out = out.sort_values(["attr_threshold", "metric", "model"])
    return out


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--qc-manifest", required=True)
    parser.add_argument("--global-universe", required=True)
    parser.add_argument("--path-unstrat", required=True)
    parser.add_argument("--path-strat", required=True)
    parser.add_argument("--path-coverage", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--coverage-threshold", type=float, default=0.5)
    parser.add_argument("--relative-threshold", type=float, default=0.01)
    parser.add_argument("--absolute-threshold-mode", default="p1")
    parser.add_argument("--attr-thresholds", default="0,0.5,0.7")
    parser.add_argument("--chunksize", type=int, default=50000)
    parser.add_argument("--min-pathway-model-n", type=int, default=30)

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "03_contribution_architecture")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"coverage_threshold: {args.coverage_threshold}")
    run_info.append(f"relative_threshold: {args.relative_threshold}")
    run_info.append(f"absolute_threshold_mode: {args.absolute_threshold_mode}")
    run_info.append(f"attr_thresholds: {args.attr_thresholds}")

    attr_thresholds = parse_thresholds(args.attr_thresholds)

    # -------------------------------------------------------------------------
    # 1. Load QC manifest and locked samples
    # -------------------------------------------------------------------------
    qc = pd.read_csv(args.qc_manifest, sep="\t")
    qc["sample_id"] = qc["sample_id"].map(normalize_sample_name)

    if "group" not in qc.columns:
        raise ValueError("QC manifest must contain group column.")

    if "log1p_GeneFamily_UNMAPPED_CPM" not in qc.columns:
        if "GeneFamily_UNMAPPED_CPM" not in qc.columns:
            raise ValueError("QC manifest must contain GeneFamily_UNMAPPED_CPM.")
        qc["log1p_GeneFamily_UNMAPPED_CPM"] = np.log1p(
            pd.to_numeric(qc["GeneFamily_UNMAPPED_CPM"], errors="coerce")
        )

    locked_samples = qc["sample_id"].tolist()

    # -------------------------------------------------------------------------
    # 2. Load universe
    # -------------------------------------------------------------------------
    universe = pd.read_csv(args.global_universe, sep="\t")
    if "feature" not in universe.columns:
        raise ValueError("global_pathway_universe.tsv must contain feature column.")

    universe_features = universe["feature"].astype(str).tolist()

    # -------------------------------------------------------------------------
    # 3. Load unstratified abundance and coverage for universe pathways
    # -------------------------------------------------------------------------
    print("[Step07] Loading unstratified pathway abundance...", file=sys.stderr)
    unstrat = read_humann_matrix(
        args.path_unstrat,
        locked_samples,
        selected_features=universe_features,
        agg="sum",
    )

    print("[Step07] Loading pathway coverage...", file=sys.stderr)
    coverage = read_humann_matrix(
        args.path_coverage,
        locked_samples,
        selected_features=universe_features,
        agg="max",
    )

    missing_u = sorted(set(universe_features) - set(unstrat.index))
    missing_c = sorted(set(universe_features) - set(coverage.index))
    if missing_u:
        raise ValueError(f"Universe pathways missing from unstratified table: {missing_u[:10]}")
    if missing_c:
        raise ValueError(f"Universe pathways missing from coverage table: {missing_c[:10]}")

    unstrat = unstrat.loc[universe_features, locked_samples]
    coverage = coverage.loc[universe_features, locked_samples]

    # -------------------------------------------------------------------------
    # 4. First pass through stratified table:
    #    attributed abundance and absolute threshold
    # -------------------------------------------------------------------------
    print("[Step07] First pass over stratified table: attribution and absolute threshold...", file=sys.stderr)

    attributed_sum, nonzero_values = scan_stratified_for_attribution_and_abs_threshold(
        path_strat=args.path_strat,
        locked_samples=locked_samples,
        universe_features=universe_features,
        chunksize=args.chunksize,
    )

    absolute_threshold = choose_absolute_threshold(nonzero_values, args.absolute_threshold_mode)

    with np.errstate(divide="ignore", invalid="ignore"):
        attributed_fraction_matrix = attributed_sum / unstrat.replace(0, np.nan)

    attributed_fraction_long = make_attributed_fraction_long(
        attributed_sum=attributed_sum,
        unstrat=unstrat,
        coverage=coverage,
        locked_samples=locked_samples,
        universe_features=universe_features,
    )

    attributed_fraction_long.to_csv(
        os.path.join(outdir, "sample_pathway_attributed_fraction.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 5. Second pass: effective species-pathway edges
    # -------------------------------------------------------------------------
    print("[Step07] Second pass over stratified table: effective edges...", file=sys.stderr)

    edges = build_effective_edges(
        path_strat=args.path_strat,
        locked_samples=locked_samples,
        universe_features=universe_features,
        unstrat=unstrat,
        coverage=coverage,
        attributed_fraction=attributed_fraction_matrix,
        relative_threshold=args.relative_threshold,
        absolute_threshold=absolute_threshold,
        coverage_threshold=args.coverage_threshold,
        chunksize=args.chunksize,
    )

    edges.to_csv(
        os.path.join(outdir, "effective_species_pathway_edges.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 6. Sample-pathway contribution metrics
    # -------------------------------------------------------------------------
    print("[Step07] Computing sample-pathway contribution metrics...", file=sys.stderr)

    sample_pathway = compute_sample_pathway_metrics(edges)

    sample_pathway = sample_pathway.merge(
        attributed_fraction_long,
        on=["sample_id", "pathway"],
        how="left",
    )

    sample_pathway.to_csv(
        os.path.join(outdir, "sample_pathway_contribution_metrics.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 7. Sample summaries by AttributedFraction threshold
    # -------------------------------------------------------------------------
    print("[Step07] Summarizing by sample and AttributedFraction threshold...", file=sys.stderr)

    sample_summary = summarize_by_sample(
        sample_pathway=sample_pathway,
        qc=qc,
        attr_thresholds=attr_thresholds,
    )

    sample_summary.to_csv(
        os.path.join(outdir, "sample_contribution_architecture_summary_by_attr_threshold.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 8. Sample-level models
    # -------------------------------------------------------------------------
    sample_metrics = [
        "NPathwaysWithContributionMetrics",
        "MeanContributorRichness",
        "MeanFRI",
        "MeanTopContributorFraction",
        "MeanAttributedFraction",
        "MeanEffectiveContributionCPM",
        "MeanUnstratifiedPathwayCPM",
        "MeanPathCoverage",
        "FunctionalStreamliningScore",
    ]

    sample_models = fit_sample_models(sample_summary, sample_metrics)

    sample_models.to_csv(
        os.path.join(outdir, "contribution_architecture_sample_models_by_attr_threshold.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 9. Pathway-level exploratory models
    # -------------------------------------------------------------------------
    print("[Step07] Running pathway-level exploratory models...", file=sys.stderr)

    pathway_models = fit_pathway_models(
        sample_pathway=sample_pathway,
        qc=qc,
        attr_thresholds=attr_thresholds,
        min_n=args.min_pathway_model_n,
    )

    pathway_models.to_csv(
        os.path.join(outdir, "pathway_contribution_models_by_attr_threshold.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 10. Threshold summary
    # -------------------------------------------------------------------------
    threshold_summary = make_threshold_summary(sample_models)

    threshold_summary.to_csv(
        os.path.join(outdir, "contribution_architecture_threshold_summary.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 11. Run info
    # -------------------------------------------------------------------------
    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N locked samples: {len(locked_samples)}")
    run_info.append(f"N universe pathways: {len(universe_features)}")
    run_info.append(f"N nonzero stratified CPM values used for absolute threshold: {nonzero_values.size}")
    run_info.append(f"absolute_threshold_value: {absolute_threshold}")
    run_info.append(f"N effective edges: {edges.shape[0]}")
    run_info.append(f"N sample-pathway contribution metric rows: {sample_pathway.shape[0]}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step07] Done.", file=sys.stderr)
    print(f"[Step07] Output directory: {outdir}", file=sys.stderr)
    print(f"[Step07] Absolute threshold value: {absolute_threshold}", file=sys.stderr)
    print(f"[Step07] Effective edges: {edges.shape[0]}", file=sys.stderr)
    print(f"[Step07] Sample-pathway metric rows: {sample_pathway.shape[0]}", file=sys.stderr)


if __name__ == "__main__":
    main()