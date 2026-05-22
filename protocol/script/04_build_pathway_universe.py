#!/usr/bin/env python3

"""
Step06. Build global pathway universe

Purpose:
    Define a reliable global pathway universe for downstream species-pathway
    contribution architecture analysis.

Why this step matters:
    FRI, ContributorRichness and TopContributorFraction should only be calculated
    for pathways that are reliably detected and covered. Low-coverage or very
    rare pathways can create unstable or misleading contribution metrics.

Inputs:
    1. Step04 QC manifest:
       combined_qc_metrics.tsv

    2. HUMAnN pathway abundance table:
       all_samples_pathabundance_cpm_unstratified.tsv

    3. HUMAnN pathway coverage table:
       all_samples_pathcoverage.tsv

Main filtering rule:
    A pathway is included in the global universe if:
        pathcoverage >= coverage_threshold
        AND unstratified pathway CPM > abundance_threshold
        in at least prevalence_threshold fraction of locked samples.

Default:
    coverage_threshold = 0.5
    abundance_threshold = 0.0
    prevalence_threshold = 0.20

Outputs:
    02_pathway_universe/global_pathway_universe.tsv
    02_pathway_universe/pathway_universe_diagnostic.tsv
    02_pathway_universe/sample_pathway_universe_summary.tsv
    02_pathway_universe/technical_rows_diagnostic.tsv
    02_pathway_universe/run_info.txt
"""

import argparse
import gzip
import os
import re
import sys
from datetime import datetime

import numpy as np
import pandas as pd


TECHNICAL_ROWS = {
    "UNMAPPED",
    "UNINTEGRATED",
    "UNGROUPED",
}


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
        "_pathabundance_cpm_unstratified",
        "_pathabundance_cpm_stratified",
        "_pathabundance_cpm",
        "_pathabundance",
        "_pathcoverage",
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


def read_humann_matrix(path, locked_samples):
    """
    Read a HUMAnN joined table and return:
        matrix:
            rows = features
            columns = normalized sample IDs
        feature_col:
            original feature column name
        sample_map:
            raw column to normalized sample ID mapping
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

    values = df[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    values.columns = [raw_to_sample[c] for c in wanted_raw]

    # Collapse duplicated normalized sample columns if any.
    values = values.T.groupby(level=0).first().T

    values.insert(0, "feature", df["feature"].astype(str).values)

    # Collapse duplicated feature rows if any.
    values = values.groupby("feature", as_index=True).sum()

    # Reorder samples according to locked sample order.
    ordered_cols = [s for s in locked_samples if s in values.columns]
    values = values[ordered_cols]

    sample_map = pd.DataFrame({
        "raw_column": wanted_raw,
        "sample_id": [raw_to_sample[c] for c in wanted_raw],
    })

    return values, feature_col, sample_map


def parse_pathway_id_name(feature):
    """
    HUMAnN MetaCyc pathway rows often look like:
        PWY-1234: pathway name

    This function separates ID and name for readability.
    """
    feature = str(feature)

    if ":" in feature:
        pathway_id, pathway_name = feature.split(":", 1)
        return pathway_id.strip(), pathway_name.strip()

    return feature.strip(), ""


def is_technical_feature(feature):
    feature = str(feature).strip()

    if feature in TECHNICAL_ROWS:
        return True

    if feature.upper() in TECHNICAL_ROWS:
        return True

    return False


def is_valid_unstratified_pathway(feature):
    feature = str(feature).strip()

    if not feature:
        return False

    if is_technical_feature(feature):
        return False

    if "|" in feature:
        return False

    return True


def build_pathway_universe(
    abundance,
    coverage,
    coverage_threshold,
    abundance_threshold,
    prevalence_threshold,
):
    """
    abundance:
        pathway abundance CPM matrix, rows = pathways, columns = samples

    coverage:
        pathcoverage matrix, rows = pathways, columns = samples
    """
    shared_features = sorted(set(abundance.index) & set(coverage.index))
    samples = sorted(set(abundance.columns) & set(coverage.columns))

    if len(shared_features) == 0:
        raise ValueError("No shared pathway features between abundance and coverage tables.")

    if len(samples) == 0:
        raise ValueError("No shared samples between abundance and coverage tables.")

    abundance = abundance.loc[shared_features, samples]
    coverage = coverage.loc[shared_features, samples]

    rows = []

    for feature in shared_features:
        abund = pd.to_numeric(abundance.loc[feature], errors="coerce").fillna(0.0)
        cov = pd.to_numeric(coverage.loc[feature], errors="coerce").fillna(0.0)

        abundance_positive = abund > abundance_threshold
        coverage_pass = cov >= coverage_threshold
        joint_pass = abundance_positive & coverage_pass

        pathway_id, pathway_name = parse_pathway_id_name(feature)

        valid_pathway = is_valid_unstratified_pathway(feature)

        n_samples = len(samples)
        n_abund_pos = int(abundance_positive.sum())
        n_cov_pass = int(coverage_pass.sum())
        n_joint_pass = int(joint_pass.sum())

        prevalence_joint = n_joint_pass / n_samples if n_samples > 0 else np.nan

        in_universe = (
            valid_pathway
            and prevalence_joint >= prevalence_threshold
        )

        if not valid_pathway:
            if is_technical_feature(feature):
                reason = "technical_row"
            elif "|" in feature:
                reason = "stratified_row"
            else:
                reason = "invalid_feature"
        elif prevalence_joint < prevalence_threshold:
            reason = "low_joint_prevalence"
        else:
            reason = "included"

        rows.append({
            "feature": feature,
            "pathway_id": pathway_id,
            "pathway_name": pathway_name,
            "valid_unstratified_pathway": int(valid_pathway),
            "n_samples": n_samples,
            "n_abundance_positive": n_abund_pos,
            "n_coverage_ge_threshold": n_cov_pass,
            "n_joint_abundance_positive_and_coverage_ge_threshold": n_joint_pass,
            "prevalence_abundance_positive": n_abund_pos / n_samples,
            "prevalence_coverage_ge_threshold": n_cov_pass / n_samples,
            "prevalence_joint": prevalence_joint,
            "mean_abundance_cpm": float(abund.mean()),
            "median_abundance_cpm": float(abund.median()),
            "max_abundance_cpm": float(abund.max()),
            "mean_coverage": float(cov.mean()),
            "median_coverage": float(cov.median()),
            "max_coverage": float(cov.max()),
            "coverage_threshold": coverage_threshold,
            "abundance_threshold": abundance_threshold,
            "prevalence_threshold": prevalence_threshold,
            "in_global_universe": int(in_universe),
            "exclusion_reason": reason,
        })

    diagnostic = pd.DataFrame(rows)
    diagnostic = diagnostic.sort_values(
        ["in_global_universe", "prevalence_joint", "mean_abundance_cpm"],
        ascending=[False, False, False],
    )

    universe = diagnostic.loc[diagnostic["in_global_universe"] == 1].copy()
    universe = universe[[
        "feature",
        "pathway_id",
        "pathway_name",
        "n_samples",
        "n_joint_abundance_positive_and_coverage_ge_threshold",
        "prevalence_joint",
        "mean_abundance_cpm",
        "median_abundance_cpm",
        "mean_coverage",
        "median_coverage",
    ]]

    return universe, diagnostic


def sample_pathway_summary(abundance, coverage, universe_features, coverage_threshold, abundance_threshold):
    """
    Per-sample summary within the selected universe.
    This helps identify whether one group has fewer analyzable pathways.
    """
    samples = sorted(set(abundance.columns) & set(coverage.columns))

    abundance = abundance.loc[universe_features, samples]
    coverage = coverage.loc[universe_features, samples]

    rows = []

    for sample in samples:
        abund = pd.to_numeric(abundance[sample], errors="coerce").fillna(0.0)
        cov = pd.to_numeric(coverage[sample], errors="coerce").fillna(0.0)

        abundance_positive = abund > abundance_threshold
        coverage_pass = cov >= coverage_threshold
        joint_pass = abundance_positive & coverage_pass

        rows.append({
            "sample_id": sample,
            "n_universe_pathways": len(universe_features),
            "n_universe_abundance_positive": int(abundance_positive.sum()),
            "n_universe_coverage_ge_threshold": int(coverage_pass.sum()),
            "n_universe_joint_pass": int(joint_pass.sum()),
            "fraction_universe_joint_pass": float(joint_pass.mean()) if len(joint_pass) else np.nan,
            "total_universe_abundance_cpm": float(abund.sum()),
            "mean_universe_coverage": float(cov.mean()),
        })

    return pd.DataFrame(rows)


def technical_rows_diagnostic(abundance, coverage):
    features = sorted((set(abundance.index) | set(coverage.index)) & TECHNICAL_ROWS)
    rows = []

    for feature in features:
        row = {"feature": feature}

        if feature in abundance.index:
            x = pd.to_numeric(abundance.loc[feature], errors="coerce").fillna(0.0)
            row["abundance_present"] = 1
            row["abundance_mean_cpm"] = float(x.mean())
            row["abundance_median_cpm"] = float(x.median())
            row["abundance_max_cpm"] = float(x.max())
        else:
            row["abundance_present"] = 0
            row["abundance_mean_cpm"] = np.nan
            row["abundance_median_cpm"] = np.nan
            row["abundance_max_cpm"] = np.nan

        if feature in coverage.index:
            y = pd.to_numeric(coverage.loc[feature], errors="coerce").fillna(0.0)
            row["coverage_present"] = 1
            row["coverage_mean"] = float(y.mean())
            row["coverage_median"] = float(y.median())
            row["coverage_max"] = float(y.max())
        else:
            row["coverage_present"] = 0
            row["coverage_mean"] = np.nan
            row["coverage_median"] = np.nan
            row["coverage_max"] = np.nan

        rows.append(row)

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--qc-manifest", required=True)
    parser.add_argument("--path-unstrat", required=True)
    parser.add_argument("--path-coverage", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--coverage-threshold", type=float, default=0.5)
    parser.add_argument("--abundance-threshold", type=float, default=0.0)
    parser.add_argument("--prevalence-threshold", type=float, default=0.20)

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "02_pathway_universe")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"coverage_threshold: {args.coverage_threshold}")
    run_info.append(f"abundance_threshold: {args.abundance_threshold}")
    run_info.append(f"prevalence_threshold: {args.prevalence_threshold}")

    qc = pd.read_csv(args.qc_manifest, sep="\t")
    if "sample_id" not in qc.columns:
        raise ValueError("QC manifest must contain sample_id column.")

    locked_samples = qc["sample_id"].map(normalize_sample_name).tolist()

    abundance, abundance_feature_col, abundance_sample_map = read_humann_matrix(
        args.path_unstrat,
        locked_samples,
    )

    coverage, coverage_feature_col, coverage_sample_map = read_humann_matrix(
        args.path_coverage,
        locked_samples,
    )

    abundance_sample_map.to_csv(
        os.path.join(outdir, "path_unstratified_sample_column_map.tsv"),
        sep="\t",
        index=False,
    )

    coverage_sample_map.to_csv(
        os.path.join(outdir, "pathcoverage_sample_column_map.tsv"),
        sep="\t",
        index=False,
    )

    universe, diagnostic = build_pathway_universe(
        abundance=abundance,
        coverage=coverage,
        coverage_threshold=args.coverage_threshold,
        abundance_threshold=args.abundance_threshold,
        prevalence_threshold=args.prevalence_threshold,
    )

    universe.to_csv(
        os.path.join(outdir, "global_pathway_universe.tsv"),
        sep="\t",
        index=False,
    )

    diagnostic.to_csv(
        os.path.join(outdir, "pathway_universe_diagnostic.tsv"),
        sep="\t",
        index=False,
    )

    if universe.shape[0] > 0:
        sample_summary = sample_pathway_summary(
            abundance=abundance,
            coverage=coverage,
            universe_features=universe["feature"].tolist(),
            coverage_threshold=args.coverage_threshold,
            abundance_threshold=args.abundance_threshold,
        )

        sample_summary = qc[["sample_id", "group"]].merge(
            sample_summary,
            on="sample_id",
            how="left",
        )

        sample_summary.to_csv(
            os.path.join(outdir, "sample_pathway_universe_summary.tsv"),
            sep="\t",
            index=False,
        )

    tech = technical_rows_diagnostic(abundance, coverage)
    tech.to_csv(
        os.path.join(outdir, "technical_rows_diagnostic.tsv"),
        sep="\t",
        index=False,
    )

    # Small summary by group for analyzable pathway count.
    if universe.shape[0] > 0:
        group_summary = (
            sample_summary
            .groupby("group", dropna=False)
            .agg(
                n_samples=("sample_id", "count"),
                mean_n_universe_joint_pass=("n_universe_joint_pass", "mean"),
                median_n_universe_joint_pass=("n_universe_joint_pass", "median"),
                mean_fraction_universe_joint_pass=("fraction_universe_joint_pass", "mean"),
                mean_total_universe_abundance_cpm=("total_universe_abundance_cpm", "mean"),
            )
            .reset_index()
        )
    else:
        group_summary = pd.DataFrame()

    group_summary.to_csv(
        os.path.join(outdir, "sample_pathway_universe_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N locked samples: {len(locked_samples)}")
    run_info.append(f"N abundance rows: {abundance.shape[0]}")
    run_info.append(f"N coverage rows: {coverage.shape[0]}")
    run_info.append(f"N shared features: {len(set(abundance.index) & set(coverage.index))}")
    run_info.append(f"N global universe pathways: {universe.shape[0]}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step06] Done.", file=sys.stderr)
    print(f"[Step06] Output directory: {outdir}", file=sys.stderr)
    print(f"[Step06] Global universe pathways: {universe.shape[0]}", file=sys.stderr)


if __name__ == "__main__":
    main()