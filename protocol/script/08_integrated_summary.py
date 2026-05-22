#!/usr/bin/env python3

"""
Step10. Integrated summary and main figure input tables

Purpose:
    Integrate all key sample-level outputs from Step05, Step07, Step08 and Step09
    into one analysis-ready table and one publication-ready topline model table.

Scientific story:
    1. Species-level simplification
    2. Functional streamlining of pathway contribution architecture
    3. Selective enrichment of BA-associated candidate carrier taxa
    4. Depletion of butyrate-producer-associated taxa
    5. Stronger BA carrier taxon-stratified gene-family proxy signal

Important:
    This step does not create new primary biological evidence.
    It organizes and re-models core metrics consistently for reporting,
    visualization and manuscript writing.

Inputs:
    Step04:
        00_manifest_qc/combined_qc_metrics.tsv

    Step05:
        01_species_simplification/species_ecology_scores.tsv
        01_species_simplification/species_ecology_models.tsv

    Step07:
        03_contribution_architecture/sample_contribution_architecture_summary_by_attr_threshold.tsv
        03_contribution_architecture/contribution_architecture_sample_models_by_attr_threshold.tsv
        03_contribution_architecture/contribution_architecture_threshold_summary.tsv

    Step08:
        04_bile_acid_butyrate_taxa/ba_butyrate_taxa_scores.tsv
        04_bile_acid_butyrate_taxa/ba_butyrate_taxa_models.tsv

    Step09:
        05_ba_carrier_genefamily_proxy/ba_carrier_taxon_stratified_genefamily_proxy.tsv
        05_ba_carrier_genefamily_proxy/ba_carrier_genefamily_proxy_models.tsv

Outputs:
    06_integrated_summary/
        main_sample_scores.tsv
        main_sample_scores_long.tsv
        integrated_core_metric_group_summary.tsv
        integrated_core_metric_models.tsv
        integrated_core_metric_topline.tsv
        integrated_indices.tsv
        integrated_index_models.tsv
        integrated_spearman_correlation.tsv
        all_step_model_outputs_combined.tsv
        figure_input_species_simplification.tsv
        figure_input_functional_streamlining.tsv
        figure_input_ba_butyrate_taxa.tsv
        figure_input_ba_genefamily_proxy.tsv
        figure_input_main_long.tsv
        run_info.txt
"""

import argparse
import os
import sys
import re
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats


def normalize_sample_name(x):
    x = str(x).strip()
    x = os.path.basename(x)

    m = re.search(r"(SRR[0-9]+)", x)
    if m:
        return m.group(1)

    return x


def read_tsv(path, required=True):
    if not os.path.exists(path):
        if required:
            raise FileNotFoundError(path)
        return None
    return pd.read_csv(path, sep="\t")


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


def fit_models(df, metrics):
    rows = []

    for metric in metrics:
        if metric not in df.columns:
            continue

        dat = df[[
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
                y=main_dat[metric].values,
                X=X.values,
                coef_name="Centenarian",
                param_names=["Intercept", "Centenarian"],
            )

            rows.append({
                "metric": metric,
                "model": "main__Score~Group",
                "term": "Centenarian_vs_Elderly",
                **res,
            })

        # Adjusted model: Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)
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
                y=adj_dat[metric].values,
                X=X.values,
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
                **res,
            })

    out = pd.DataFrame(rows)

    if not out.empty:
        out["direction"] = np.where(
            out["estimate"] > 0,
            "higher_in_centenarian",
            np.where(out["estimate"] < 0, "lower_in_centenarian", "no_difference"),
        )

        for model_name, idx in out.groupby("model").groups.items():
            out.loc[idx, "q"] = bh_fdr(out.loc[idx, "p"].values)

    return out


def group_summary(df, metrics):
    rows = []

    for metric in metrics:
        if metric not in df.columns:
            continue

        for group, sub in df.groupby("group"):
            x = pd.to_numeric(sub[metric], errors="coerce").dropna()

            rows.append({
                "metric": metric,
                "group": group,
                "n": len(x),
                "mean": x.mean() if len(x) else np.nan,
                "sd": x.std(ddof=1) if len(x) > 1 else np.nan,
                "median": x.median() if len(x) else np.nan,
                "q1": x.quantile(0.25) if len(x) else np.nan,
                "q3": x.quantile(0.75) if len(x) else np.nan,
                "min": x.min() if len(x) else np.nan,
                "max": x.max() if len(x) else np.nan,
            })

    return pd.DataFrame(rows)


def make_long(df, metrics, module_map):
    rows = []

    keep = ["sample_id", "group"]

    for metric in metrics:
        if metric not in df.columns:
            continue

        tmp = df[keep + [metric]].copy()
        tmp = tmp.rename(columns={metric: "value"})
        tmp["metric"] = metric
        tmp["module"] = module_map.get(metric, "other")
        rows.append(tmp)

    if not rows:
        return pd.DataFrame(columns=["sample_id", "group", "metric", "module", "value"])

    out = pd.concat(rows, ignore_index=True)
    out = out[["sample_id", "group", "module", "metric", "value"]]

    return out


def spearman_correlation(df, metrics):
    rows = []

    valid_metrics = [m for m in metrics if m in df.columns]

    for i, a in enumerate(valid_metrics):
        for b in valid_metrics[i + 1:]:
            sub = df[[a, b]].apply(pd.to_numeric, errors="coerce").dropna()

            if sub.shape[0] < 3:
                rho, p = np.nan, np.nan
            else:
                rho, p = stats.spearmanr(sub[a], sub[b])

            rows.append({
                "metric_x": a,
                "metric_y": b,
                "n": sub.shape[0],
                "spearman_rho": rho,
                "p": p,
            })

    out = pd.DataFrame(rows)

    if not out.empty:
        out["q"] = bh_fdr(out["p"].values)

    return out


def combine_existing_model_outputs(paths):
    rows = []

    for step_name, path in paths.items():
        if not os.path.exists(path):
            continue

        df = pd.read_csv(path, sep="\t")
        df.insert(0, "source_step", step_name)
        df.insert(1, "source_file", path)
        rows.append(df)

    if not rows:
        return pd.DataFrame()

    return pd.concat(rows, ignore_index=True, sort=False)


def select_columns(df, columns):
    keep = [c for c in columns if c in df.columns]
    return df[keep].copy()


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--analysis-root", required=True)
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--primary-attr-threshold", type=float, default=0.5)

    args = parser.parse_args()

    analysis_root = args.analysis_root.rstrip("/")

    if args.outdir is None:
        outdir = os.path.join(analysis_root, "06_integrated_summary")
    else:
        outdir = os.path.join(args.outdir, "06_integrated_summary")

    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"analysis_root: {analysis_root}")
    run_info.append(f"primary_attr_threshold: {args.primary_attr_threshold}")

    # -------------------------------------------------------------------------
    # 1. Input paths
    # -------------------------------------------------------------------------
    path_qc = os.path.join(
        analysis_root,
        "00_manifest_qc",
        "combined_qc_metrics.tsv",
    )

    path_species_scores = os.path.join(
        analysis_root,
        "01_species_simplification",
        "species_ecology_scores.tsv",
    )

    path_species_models = os.path.join(
        analysis_root,
        "01_species_simplification",
        "species_ecology_models.tsv",
    )

    path_contrib_summary = os.path.join(
        analysis_root,
        "03_contribution_architecture",
        "sample_contribution_architecture_summary_by_attr_threshold.tsv",
    )

    path_contrib_models = os.path.join(
        analysis_root,
        "03_contribution_architecture",
        "contribution_architecture_sample_models_by_attr_threshold.tsv",
    )

    path_contrib_threshold = os.path.join(
        analysis_root,
        "03_contribution_architecture",
        "contribution_architecture_threshold_summary.tsv",
    )

    path_ba_taxa_scores = os.path.join(
        analysis_root,
        "04_bile_acid_butyrate_taxa",
        "ba_butyrate_taxa_scores.tsv",
    )

    path_ba_taxa_models = os.path.join(
        analysis_root,
        "04_bile_acid_butyrate_taxa",
        "ba_butyrate_taxa_models.tsv",
    )

    path_ba_gf_scores = os.path.join(
        analysis_root,
        "05_ba_carrier_genefamily_proxy",
        "ba_carrier_taxon_stratified_genefamily_proxy.tsv",
    )

    path_ba_gf_models = os.path.join(
        analysis_root,
        "05_ba_carrier_genefamily_proxy",
        "ba_carrier_genefamily_proxy_models.tsv",
    )

    # -------------------------------------------------------------------------
    # 2. Load tables
    # -------------------------------------------------------------------------
    qc = read_tsv(path_qc)
    species_scores = read_tsv(path_species_scores)
    contrib_summary = read_tsv(path_contrib_summary)
    ba_taxa_scores = read_tsv(path_ba_taxa_scores)
    ba_gf_scores = read_tsv(path_ba_gf_scores)

    for df in [qc, species_scores, contrib_summary, ba_taxa_scores, ba_gf_scores]:
        df["sample_id"] = df["sample_id"].map(normalize_sample_name)

    # -------------------------------------------------------------------------
    # 3. Keep primary AttributedFraction threshold from contribution architecture
    # -------------------------------------------------------------------------
    contrib_primary = contrib_summary[
        np.isclose(
            pd.to_numeric(contrib_summary["attr_threshold"], errors="coerce"),
            args.primary_attr_threshold,
        )
    ].copy()

    if contrib_primary.empty:
        raise ValueError(
            f"No contribution summary rows found for attr_threshold={args.primary_attr_threshold}"
        )

    # -------------------------------------------------------------------------
    # 4. Select columns
    # -------------------------------------------------------------------------
    qc_cols = [
        "sample_id",
        "group",
        "GeneFamily_UNMAPPED_CPM",
        "log1p_GeneFamily_UNMAPPED_CPM",
        "SpeciesDetected",
        "PathwayDetected",
        "PathCoverageDetected",
        "PathCoverageGE0_5",
        "DetectedUniRef90UnstratifiedCount",
        "DetectedUniRef90StratifiedCount",
    ]

    species_cols = [
        "sample_id",
        "SpeciesRichness",
        "ShannonDiversity",
        "EffectiveSpeciesNumber",
        "SimpsonDiversity",
        "Dominance",
        "Top5SpeciesFraction",
        "Top10SpeciesFraction",
        "SpeciesContractionScore",
    ]

    contrib_cols = [
        "sample_id",
        "attr_threshold",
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

    ba_taxa_cols = [
        "sample_id",
        "BA_Carrier_SumAbundance",
        "BA_Carrier_FractionOfSpeciesAbundance",
        "BA_Carrier_Richness",
        "BA_Carrier_Balance",
        "ButyrateProducer_SumAbundance",
        "ButyrateProducer_FractionOfSpeciesAbundance",
        "ButyrateProducer_Richness",
        "ButyrateDepletionBalance",
        "BA_to_Butyrate_Balance",
    ]

    ba_gf_cols = [
        "sample_id",
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
        "BA_Carrier_DistinctGeneFamilyDetectedCount",
    ]

    main = select_columns(qc, qc_cols)

    main = main.merge(
        select_columns(species_scores, species_cols),
        on="sample_id",
        how="left",
    )

    main = main.merge(
        select_columns(contrib_primary, contrib_cols),
        on="sample_id",
        how="left",
    )

    main = main.merge(
        select_columns(ba_taxa_scores, ba_taxa_cols),
        on="sample_id",
        how="left",
    )

    main = main.merge(
        select_columns(ba_gf_scores, ba_gf_cols),
        on="sample_id",
        how="left",
    )

    if "log1p_GeneFamily_UNMAPPED_CPM" not in main.columns:
        main["log1p_GeneFamily_UNMAPPED_CPM"] = np.log1p(
            pd.to_numeric(main["GeneFamily_UNMAPPED_CPM"], errors="coerce")
        )

    # -------------------------------------------------------------------------
    # 5. Integrated supportive indices
    # -------------------------------------------------------------------------
    # These are visualization/supportive scores, not primary endpoints.
    # They intentionally use fewer, interpretable components.
    main["SpeciesSimplificationIndex"] = (
        -zscore(main["SpeciesRichness"])
        -zscore(main["EffectiveSpeciesNumber"])
    )

    main["BACarrierEcologyIndex"] = (
        zscore(main["BA_Carrier_Balance"])
        + zscore(main["BA_Carrier_Richness"])
        + zscore(main["log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum"])
    )

    main["ButyrateDepletionIndex"] = (
        -zscore(main["ButyrateDepletionBalance"])
        -zscore(main["ButyrateProducer_SumAbundance"])
        -zscore(main["ButyrateProducer_Richness"])
    )

    main["IntegratedLongevityEcologyScore"] = (
        zscore(main["SpeciesSimplificationIndex"])
        + zscore(main["FunctionalStreamliningScore"])
        + zscore(main["BACarrierEcologyIndex"])
        + zscore(main["ButyrateDepletionIndex"])
    )

    # -------------------------------------------------------------------------
    # 6. Metric definitions
    # -------------------------------------------------------------------------
    core_metric_info = [
        # module, metric, expected_direction, primary_or_supportive
        ("Species simplification", "SpeciesRichness", "lower_in_centenarian", "primary"),
        ("Species simplification", "EffectiveSpeciesNumber", "lower_in_centenarian", "supportive"),
        ("Species simplification", "Dominance", "higher_in_centenarian", "supportive"),
        ("Species simplification", "Top5SpeciesFraction", "higher_in_centenarian", "supportive"),
        ("Species simplification", "SpeciesContractionScore", "higher_in_centenarian", "supportive"),

        ("Functional streamlining", "MeanContributorRichness", "lower_in_centenarian", "primary"),
        ("Functional streamlining", "MeanFRI", "lower_in_centenarian", "primary"),
        ("Functional streamlining", "MeanTopContributorFraction", "higher_in_centenarian", "primary"),
        ("Functional streamlining", "FunctionalStreamliningScore", "higher_in_centenarian", "primary"),
        ("Functional streamlining", "NPathwaysWithContributionMetrics", "not_primary_directional", "diagnostic"),

        ("BA carrier taxa", "BA_Carrier_SumAbundance", "higher_in_centenarian", "primary"),
        ("BA carrier taxa", "BA_Carrier_Richness", "higher_in_centenarian", "primary"),
        ("BA carrier taxa", "BA_Carrier_Balance", "higher_in_centenarian", "primary"),

        ("Butyrate axis", "ButyrateProducer_SumAbundance", "lower_in_centenarian", "primary"),
        ("Butyrate axis", "ButyrateProducer_Richness", "lower_in_centenarian", "primary"),
        ("Butyrate axis", "ButyrateDepletionBalance", "lower_in_centenarian", "primary"),
        ("Butyrate axis", "BA_to_Butyrate_Balance", "higher_in_centenarian", "supportive"),

        ("BA carrier gene-family proxy", "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum", "higher_in_centenarian", "primary"),
        ("BA carrier gene-family proxy", "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum", "higher_in_centenarian", "supportive"),
        ("BA carrier gene-family proxy", "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount", "higher_in_centenarian", "primary"),
        ("BA carrier gene-family proxy", "BA_Carrier_DistinctGeneFamilyDetectedCount", "higher_in_centenarian", "supportive"),

        ("Integrated indices", "SpeciesSimplificationIndex", "higher_in_centenarian", "supportive_index"),
        ("Integrated indices", "BACarrierEcologyIndex", "higher_in_centenarian", "supportive_index"),
        ("Integrated indices", "ButyrateDepletionIndex", "higher_in_centenarian", "supportive_index"),
        ("Integrated indices", "IntegratedLongevityEcologyScore", "higher_in_centenarian", "supportive_index"),
    ]

    metric_info = pd.DataFrame(
        core_metric_info,
        columns=["module", "metric", "expected_direction", "endpoint_role"],
    )

    core_metrics = metric_info["metric"].tolist()
    core_metrics = [m for m in core_metrics if m in main.columns]

    module_map = metric_info.set_index("metric")["module"].to_dict()

    # -------------------------------------------------------------------------
    # 7. Refit consistent integrated models
    # -------------------------------------------------------------------------
    group_sum = group_summary(main, core_metrics)
    model_sum = fit_models(main, core_metrics)

    model_sum = model_sum.merge(
        metric_info,
        on="metric",
        how="left",
    )

    model_sum["direction_matches_expected"] = np.where(
        model_sum["expected_direction"].isin(["not_primary_directional"]),
        np.nan,
        model_sum["direction"] == model_sum["expected_direction"],
    )

    topline = model_sum[
        model_sum["endpoint_role"].isin(["primary", "supportive_index"])
    ].copy()

    topline = topline.sort_values([
        "module",
        "endpoint_role",
        "metric",
        "model",
    ])

    # -------------------------------------------------------------------------
    # 8. Long-format figure inputs
    # -------------------------------------------------------------------------
    main_long = make_long(main, core_metrics, module_map)

    species_metrics = [
        "SpeciesRichness",
        "EffectiveSpeciesNumber",
        "Dominance",
        "Top5SpeciesFraction",
        "SpeciesContractionScore",
    ]

    streamlining_metrics = [
        "MeanContributorRichness",
        "MeanFRI",
        "MeanTopContributorFraction",
        "FunctionalStreamliningScore",
    ]

    ba_taxa_metrics = [
        "BA_Carrier_Balance",
        "BA_Carrier_Richness",
        "BA_Carrier_SumAbundance",
        "ButyrateDepletionBalance",
        "ButyrateProducer_SumAbundance",
        "BA_to_Butyrate_Balance",
    ]

    ba_gf_metrics = [
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
        "BA_Carrier_DistinctGeneFamilyDetectedCount",
    ]

    figure_species = make_long(main, species_metrics, module_map)
    figure_stream = make_long(main, streamlining_metrics, module_map)
    figure_ba_taxa = make_long(main, ba_taxa_metrics, module_map)
    figure_ba_gf = make_long(main, ba_gf_metrics, module_map)

    # -------------------------------------------------------------------------
    # 9. Correlation table
    # -------------------------------------------------------------------------
    corr_metrics = [
        "SpeciesRichness",
        "MeanContributorRichness",
        "MeanFRI",
        "MeanTopContributorFraction",
        "FunctionalStreamliningScore",
        "BA_Carrier_Balance",
        "BA_Carrier_Richness",
        "ButyrateDepletionBalance",
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
    ]

    corr = spearman_correlation(main, corr_metrics)

    # -------------------------------------------------------------------------
    # 10. Combine original model outputs for provenance
    # -------------------------------------------------------------------------
    existing_model_paths = {
        "step05_species": path_species_models,
        "step07_contribution": path_contrib_models,
        "step07_contribution_threshold_summary": path_contrib_threshold,
        "step08_ba_taxa": path_ba_taxa_models,
        "step09_ba_genefamily_proxy": path_ba_gf_models,
    }

    combined_existing_models = combine_existing_model_outputs(existing_model_paths)

    # -------------------------------------------------------------------------
    # 11. Save outputs
    # -------------------------------------------------------------------------
    main.to_csv(
        os.path.join(outdir, "main_sample_scores.tsv"),
        sep="\t",
        index=False,
    )

    main_long.to_csv(
        os.path.join(outdir, "main_sample_scores_long.tsv"),
        sep="\t",
        index=False,
    )

    metric_info.to_csv(
        os.path.join(outdir, "core_metric_dictionary.tsv"),
        sep="\t",
        index=False,
    )

    group_sum.to_csv(
        os.path.join(outdir, "integrated_core_metric_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    model_sum.to_csv(
        os.path.join(outdir, "integrated_core_metric_models.tsv"),
        sep="\t",
        index=False,
    )

    topline.to_csv(
        os.path.join(outdir, "integrated_core_metric_topline.tsv"),
        sep="\t",
        index=False,
    )

    integrated_index_cols = [
        "sample_id",
        "group",
        "SpeciesSimplificationIndex",
        "FunctionalStreamliningScore",
        "BACarrierEcologyIndex",
        "ButyrateDepletionIndex",
        "IntegratedLongevityEcologyScore",
    ]

    main[integrated_index_cols].to_csv(
        os.path.join(outdir, "integrated_indices.tsv"),
        sep="\t",
        index=False,
    )

    index_metrics = [
        "SpeciesSimplificationIndex",
        "FunctionalStreamliningScore",
        "BACarrierEcologyIndex",
        "ButyrateDepletionIndex",
        "IntegratedLongevityEcologyScore",
    ]

    index_models = fit_models(main, index_metrics)
    index_models.to_csv(
        os.path.join(outdir, "integrated_index_models.tsv"),
        sep="\t",
        index=False,
    )

    corr.to_csv(
        os.path.join(outdir, "integrated_spearman_correlation.tsv"),
        sep="\t",
        index=False,
    )

    combined_existing_models.to_csv(
        os.path.join(outdir, "all_step_model_outputs_combined.tsv"),
        sep="\t",
        index=False,
    )

    figure_species.to_csv(
        os.path.join(outdir, "figure_input_species_simplification.tsv"),
        sep="\t",
        index=False,
    )

    figure_stream.to_csv(
        os.path.join(outdir, "figure_input_functional_streamlining.tsv"),
        sep="\t",
        index=False,
    )

    figure_ba_taxa.to_csv(
        os.path.join(outdir, "figure_input_ba_butyrate_taxa.tsv"),
        sep="\t",
        index=False,
    )

    figure_ba_gf.to_csv(
        os.path.join(outdir, "figure_input_ba_genefamily_proxy.tsv"),
        sep="\t",
        index=False,
    )

    main_long.to_csv(
        os.path.join(outdir, "figure_input_main_long.tsv"),
        sep="\t",
        index=False,
    )

    # -------------------------------------------------------------------------
    # 12. Run info
    # -------------------------------------------------------------------------
    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N main rows: {main.shape[0]}")
    run_info.append(f"N main columns: {main.shape[1]}")
    run_info.append("Group counts:")
    for group, n in main["group"].value_counts().items():
        run_info.append(f"  {group}: {n}")
    run_info.append(f"N core metrics modeled: {len(core_metrics)}")
    run_info.append(f"Primary contribution attr_threshold used: {args.primary_attr_threshold}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step10] Done.", file=sys.stderr)
    print(f"[Step10] Output directory: {outdir}", file=sys.stderr)
    print(f"[Step10] Main sample score rows: {main.shape[0]}", file=sys.stderr)
    print(f"[Step10] Core metrics modeled: {len(core_metrics)}", file=sys.stderr)


if __name__ == "__main__":
    main()