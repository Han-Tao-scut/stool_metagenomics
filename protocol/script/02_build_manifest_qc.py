#!/usr/bin/env python3

"""
Step04. Build analysis manifest and QC metrics

Project:
    Centenarian stool metagenomics re-analysis

Purpose:
    1. Check sample overlap across metadata, MetaPhlAn and HUMAnN joined tables.
    2. Lock the final analysis cohort.
    3. Extract basic QC and technical metrics for downstream sensitivity models.
    4. Generate combined_qc_metrics.tsv for all later analyses.

Main downstream reason:
    Later analyses compare biological scores such as:
        SpeciesRichness
        MeanFRI
        MeanContributorRichness
        FunctionalStreamliningScore
        BA_Carrier_Balance
        ButyrateDepletionBalance

    These scores come from different tables. Therefore, before any biological
    comparison, we must make sure every sample is present in all required inputs.

Expected inputs:
    sample_metadata.tsv
    merged_metaphlan_species.tsv
    all_samples_pathabundance_cpm_unstratified.tsv
    all_samples_pathabundance_cpm_stratified.tsv
    all_samples_pathcoverage.tsv
    all_samples_genefamilies_cpm.tsv

Expected outputs:
    00_manifest_qc/sample_overlap_report.tsv
    00_manifest_qc/group_counts.tsv
    00_manifest_qc/combined_qc_metrics.tsv
    00_manifest_qc/qc_group_comparison.tsv
    00_manifest_qc/qc_spearman_report.tsv
    00_manifest_qc/run_info.txt
"""

import argparse
import gzip
import os
import re
import sys
from datetime import datetime

import numpy as np
import pandas as pd

try:
    from scipy import stats
    SCIPY_AVAILABLE = True
except Exception:
    SCIPY_AVAILABLE = False


TECHNICAL_FEATURES = {
    "UNMAPPED",
    "UNINTEGRATED",
    "UNGROUPED",
}


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def normalize_sample_name(x):
    """
    Normalize HUMAnN / MetaPhlAn joined-table column names.

    HUMAnN joined tables sometimes use file-derived names such as:
        SRRxxxx_genefamilies_cpm
        SRRxxxx_pathabundance_cpm
        SRRxxxx_pathcoverage

    This function tries to recover the SRR accession when present.
    """
    x = str(x).strip()
    x = os.path.basename(x)

    # Prefer SRR accession if present.
    m = re.search(r"(SRR[0-9]+)", x)
    if m:
        return m.group(1)

    # Otherwise remove common HUMAnN suffixes.
    suffixes = [
        ".tsv",
        ".txt",
        ".gz",
        "_genefamilies_cpm",
        "_genefamilies",
        "_pathabundance_cpm_stratified",
        "_pathabundance_cpm_unstratified",
        "_pathabundance_cpm",
        "_pathabundance",
        "_pathcoverage",
        "_profile",
        "_metaphlan",
        "_Abundance",
    ]

    changed = True
    while changed:
        changed = False
        for s in suffixes:
            if x.endswith(s):
                x = x[: -len(s)]
                changed = True

    return x


def read_metadata(path, sample_col=None, group_col=None):
    sep = "\t" if str(path).endswith((".tsv", ".txt")) else ","
    md = pd.read_csv(path, sep=sep)

    if sample_col is None:
        candidates = ["sample_id", "sample", "SampleID", "Sample_ID", "Run", "run", "run_accession", "sra", "SRR"]
        sample_col = next((c for c in candidates if c in md.columns), None)

    if group_col is None:
        candidates = ["group", "Group", "age_group", "AgeGroup", "phenotype", "status"]
        group_col = next((c for c in candidates if c in md.columns), None)

    if sample_col is None:
        raise ValueError("Cannot find sample_id column in metadata. Please provide --sample-col.")

    if group_col is None:
        raise ValueError("Cannot find group column in metadata. Please provide --group-col.")

    md = md[[sample_col, group_col]].copy()
    md.columns = ["sample_id", "group"]
    md["sample_id"] = md["sample_id"].map(normalize_sample_name)
    md["group"] = md["group"].astype(str).str.strip()

    group_map = {
        "CE": "Centenarian",
        "Centenarian": "Centenarian",
        "centenarian": "Centenarian",
        "C": "Centenarian",
        "Older": "Elderly",
        "older": "Elderly",
        "Elderly": "Elderly",
        "elderly": "Elderly",
        "Old": "Elderly",
        "old": "Elderly",
        "85-89": "Elderly",
        "85_89": "Elderly",
    }
    md["group"] = md["group"].map(lambda x: group_map.get(x, x))

    duplicated = md["sample_id"][md["sample_id"].duplicated()].unique().tolist()
    if duplicated:
        raise ValueError(f"Duplicated sample_id in metadata: {duplicated[:10]}")

    valid_groups = {"Centenarian", "Elderly"}
    invalid = sorted(set(md["group"]) - valid_groups)
    if invalid:
        raise ValueError(f"Invalid group labels after mapping: {invalid}. Expected Centenarian/Elderly.")

    return md


def read_table_header_samples(path):
    with open_text(path) as f:
        header = None
        for line in f:
            if line.strip():
                header = line.rstrip("\n").split("\t")
                break

    if header is None or len(header) < 2:
        raise ValueError(f"Cannot read header or sample columns from {path}")

    feature_col = header[0]
    raw_samples = header[1:]
    norm_samples = [normalize_sample_name(x) for x in raw_samples]

    sample_map = pd.DataFrame({
        "raw_column": raw_samples,
        "sample_id": norm_samples,
    })

    return feature_col, raw_samples, norm_samples, sample_map


def make_overlap_report(metadata_samples, table_sample_sets):
    rows = []
    md_set = set(metadata_samples)

    for name, samples in table_sample_sets.items():
        s = set(samples)
        rows.append({
            "table": name,
            "n_samples": len(s),
            "n_in_metadata": len(s & md_set),
            "n_missing_from_table_among_metadata": len(md_set - s),
            "n_extra_not_in_metadata": len(s - md_set),
            "missing_from_table_among_metadata": ",".join(sorted(md_set - s)),
            "extra_not_in_metadata": ",".join(sorted(s - md_set)),
        })

    all_sets = [md_set] + [set(v) for v in table_sample_sets.values()]
    locked = set.intersection(*all_sets)

    rows.append({
        "table": "LOCKED_INTERSECTION",
        "n_samples": len(locked),
        "n_in_metadata": len(locked & md_set),
        "n_missing_from_table_among_metadata": len(md_set - locked),
        "n_extra_not_in_metadata": 0,
        "missing_from_table_among_metadata": ",".join(sorted(md_set - locked)),
        "extra_not_in_metadata": "",
    })

    return pd.DataFrame(rows), sorted(locked)


def read_selected_rows(path, locked_samples, targets):
    """
    Extract exact technical rows such as UNMAPPED / UNINTEGRATED.

    Returns:
        dict[target_feature] = pd.Series indexed by locked_samples
    """
    feature_col, raw_samples, norm_samples, sample_map = read_table_header_samples(path)

    raw_to_norm = dict(zip(raw_samples, norm_samples))
    wanted_raw_cols = [raw for raw, norm in raw_to_norm.items() if norm in locked_samples]
    wanted_norm_cols = [raw_to_norm[raw] for raw in wanted_raw_cols]

    result = {
        t: pd.Series(np.nan, index=locked_samples, dtype="float64")
        for t in targets
    }

    target_set = set(targets)

    with open_text(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        raw_col_to_idx = {c: i for i, c in enumerate(header)}
        wanted_idx = [raw_col_to_idx[c] for c in wanted_raw_cols]

        for line in f:
            parts = line.rstrip("\n").split("\t")
            feature = parts[0]

            if feature not in target_set:
                continue

            values = []
            for idx in wanted_idx:
                if idx < len(parts):
                    try:
                        values.append(float(parts[idx]))
                    except Exception:
                        values.append(np.nan)
                else:
                    values.append(np.nan)

            s = pd.Series(values, index=wanted_norm_cols, dtype="float64")
            s = s.groupby(level=0).first()
            result[feature].loc[s.index] = s

    return result


def chunk_count_detected(
    path,
    locked_samples,
    feature_filter,
    value_threshold=0.0,
    chunksize=50000,
):
    """
    Count detected features per sample in a large joined table.

    feature_filter(feature_name) should return True/False.
    """
    counts = pd.Series(0, index=locked_samples, dtype="int64")

    # Determine raw columns corresponding to locked samples.
    feature_col, raw_samples, norm_samples, sample_map = read_table_header_samples(path)
    raw_to_norm = dict(zip(raw_samples, norm_samples))
    wanted_raw_cols = [raw for raw, norm in raw_to_norm.items() if norm in locked_samples]

    if not wanted_raw_cols:
        return counts

    usecols = [feature_col] + wanted_raw_cols

    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=usecols,
        chunksize=chunksize,
        low_memory=False,
    ):
        chunk = chunk.rename(columns={feature_col: "feature"})
        keep = chunk["feature"].map(feature_filter)
        chunk = chunk.loc[keep]

        if chunk.empty:
            continue

        data = chunk[wanted_raw_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        detected = (data > value_threshold).sum(axis=0)

        detected.index = [raw_to_norm[x] for x in detected.index]
        detected = detected.groupby(level=0).sum()
        counts.loc[detected.index] += detected.astype("int64")

    return counts


def safe_welch(x, y):
    x = pd.Series(x).dropna().astype(float)
    y = pd.Series(y).dropna().astype(float)
    if len(x) < 2 or len(y) < 2:
        return np.nan
    if SCIPY_AVAILABLE:
        return stats.ttest_ind(x, y, equal_var=False).pvalue
    return np.nan


def safe_mannwhitney(x, y):
    x = pd.Series(x).dropna().astype(float)
    y = pd.Series(y).dropna().astype(float)
    if len(x) < 2 or len(y) < 2:
        return np.nan
    if SCIPY_AVAILABLE:
        return stats.mannwhitneyu(x, y, alternative="two-sided").pvalue
    return np.nan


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


def group_compare_qc(df, metrics):
    rows = []

    for metric in metrics:
        if metric not in df.columns:
            continue

        ce = df.loc[df["group"] == "Centenarian", metric]
        el = df.loc[df["group"] == "Elderly", metric]

        rows.append({
            "metric": metric,
            "centenarian_n": ce.notna().sum(),
            "elderly_n": el.notna().sum(),
            "centenarian_mean": ce.mean(),
            "elderly_mean": el.mean(),
            "mean_difference_Centenarian_minus_Elderly": ce.mean() - el.mean(),
            "centenarian_median": ce.median(),
            "elderly_median": el.median(),
            "welch_p": safe_welch(ce, el),
            "mannwhitney_p": safe_mannwhitney(ce, el),
        })

    out = pd.DataFrame(rows)
    if not out.empty:
        out["welch_q"] = bh_fdr(out["welch_p"].values)
        out["mannwhitney_q"] = bh_fdr(out["mannwhitney_p"].values)

    return out


def spearman_qc_report(df, metrics):
    rows = []

    if not SCIPY_AVAILABLE:
        return pd.DataFrame(columns=["metric_x", "metric_y", "spearman_rho", "p"])

    for i, a in enumerate(metrics):
        for b in metrics[i + 1:]:
            sub = df[[a, b]].dropna()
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


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--metadata", required=True)
    parser.add_argument("--metaphlan", required=True)
    parser.add_argument("--path-unstrat", required=True)
    parser.add_argument("--path-strat", required=True)
    parser.add_argument("--path-coverage", required=True)
    parser.add_argument("--genefamilies", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--sample-col", default=None)
    parser.add_argument("--group-col", default=None)
    parser.add_argument("--chunksize", type=int, default=50000)

    parser.add_argument(
        "--skip-genefamily-detected-counts",
        action="store_true",
        help="Use this if all_samples_genefamilies_cpm.tsv is too large and you only want UNMAPPED CPM.",
    )

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "00_manifest_qc")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"SciPy available: {SCIPY_AVAILABLE}")

    # -------------------------------------------------------------------------
    # 1. Metadata
    # -------------------------------------------------------------------------
    md = read_metadata(args.metadata, args.sample_col, args.group_col)
    metadata_samples = md["sample_id"].tolist()

    # -------------------------------------------------------------------------
    # 2. Header sample sets
    # -------------------------------------------------------------------------
    table_paths = {
        "metaphlan_species": args.metaphlan,
        "path_unstratified": args.path_unstrat,
        "path_stratified": args.path_strat,
        "path_coverage": args.path_coverage,
        "genefamilies": args.genefamilies,
    }

    table_sample_sets = {}
    sample_maps = []

    for name, path in table_paths.items():
        feature_col, raw_samples, norm_samples, sample_map = read_table_header_samples(path)
        table_sample_sets[name] = norm_samples
        sample_map.insert(0, "table", name)
        sample_maps.append(sample_map)

    sample_maps = pd.concat(sample_maps, ignore_index=True)
    sample_maps.to_csv(os.path.join(outdir, "sample_column_name_map.tsv"), sep="\t", index=False)

    overlap_report, locked_samples_sorted = make_overlap_report(metadata_samples, table_sample_sets)
    overlap_report.to_csv(os.path.join(outdir, "sample_overlap_report.tsv"), sep="\t", index=False)

    locked = set(locked_samples_sorted)
    if len(locked) == 0:
        raise ValueError("No locked samples found across all inputs.")

    md_locked = md.loc[md["sample_id"].isin(locked)].copy()
    md_locked["sample_id"] = pd.Categorical(
        md_locked["sample_id"],
        categories=metadata_samples,
        ordered=True,
    )
    md_locked = md_locked.sort_values("sample_id")
    md_locked["sample_id"] = md_locked["sample_id"].astype(str)

    group_counts = md_locked["group"].value_counts().rename_axis("group").reset_index(name="n")
    group_counts.to_csv(os.path.join(outdir, "group_counts.tsv"), sep="\t", index=False)

    # -------------------------------------------------------------------------
    # 3. Build manifest base
    # -------------------------------------------------------------------------
    qc = md_locked.copy()

    for name, samples in table_sample_sets.items():
        qc[f"Has_{name}"] = qc["sample_id"].isin(set(samples)).astype(int)

    locked_samples = qc["sample_id"].tolist()

    # -------------------------------------------------------------------------
    # 4. Detected species from MetaPhlAn species table
    # -------------------------------------------------------------------------
    print("[Step04] Counting detected species from MetaPhlAn table...", file=sys.stderr)

    species_count = chunk_count_detected(
        args.metaphlan,
        locked_samples,
        feature_filter=lambda f: ("s__" in str(f)) and ("t__" not in str(f)),
        value_threshold=0.0,
        chunksize=args.chunksize,
    )
    qc["SpeciesDetected"] = qc["sample_id"].map(species_count).astype("Int64")

    # -------------------------------------------------------------------------
    # 5. Pathway technical rows and detected pathway counts
    # -------------------------------------------------------------------------
    print("[Step04] Extracting pathway UNMAPPED / UNINTEGRATED rows...", file=sys.stderr)

    path_tech = read_selected_rows(
        args.path_unstrat,
        locked_samples,
        targets=["UNMAPPED", "UNINTEGRATED"],
    )
    qc["Pathway_UNMAPPED_CPM"] = qc["sample_id"].map(path_tech["UNMAPPED"])
    qc["Pathway_UNINTEGRATED_CPM"] = qc["sample_id"].map(path_tech["UNINTEGRATED"])

    print("[Step04] Counting detected unstratified pathways...", file=sys.stderr)

    pathway_count = chunk_count_detected(
        args.path_unstrat,
        locked_samples,
        feature_filter=lambda f: (
            str(f) not in TECHNICAL_FEATURES
            and "|" not in str(f)
        ),
        value_threshold=0.0,
        chunksize=args.chunksize,
    )
    qc["PathwayDetected"] = qc["sample_id"].map(pathway_count).astype("Int64")

    # -------------------------------------------------------------------------
    # 6. Path coverage counts
    # -------------------------------------------------------------------------
    print("[Step04] Counting pathway coverage metrics...", file=sys.stderr)

    pathcov_detected = chunk_count_detected(
        args.path_coverage,
        locked_samples,
        feature_filter=lambda f: str(f) not in TECHNICAL_FEATURES,
        value_threshold=0.0,
        chunksize=args.chunksize,
    )
    pathcov_ge05 = chunk_count_detected(
        args.path_coverage,
        locked_samples,
        feature_filter=lambda f: str(f) not in TECHNICAL_FEATURES,
        value_threshold=0.499999,
        chunksize=args.chunksize,
    )

    qc["PathCoverageDetected"] = qc["sample_id"].map(pathcov_detected).astype("Int64")
    qc["PathCoverageGE0_5"] = qc["sample_id"].map(pathcov_ge05).astype("Int64")

    # -------------------------------------------------------------------------
    # 7. Gene-family technical rows and detected counts
    # -------------------------------------------------------------------------
    print("[Step04] Extracting gene-family UNMAPPED row...", file=sys.stderr)

    gf_tech = read_selected_rows(
        args.genefamilies,
        locked_samples,
        targets=["UNMAPPED"],
    )
    qc["GeneFamily_UNMAPPED_CPM"] = qc["sample_id"].map(gf_tech["UNMAPPED"])

    if args.skip_genefamily_detected_counts:
        qc["DetectedUniRef90UnstratifiedCount"] = pd.NA
        qc["DetectedUniRef90StratifiedCount"] = pd.NA
    else:
        print("[Step04] Counting detected unstratified gene families...", file=sys.stderr)

        gf_unstrat_count = chunk_count_detected(
            args.genefamilies,
            locked_samples,
            feature_filter=lambda f: (
                str(f) not in TECHNICAL_FEATURES
                and "|" not in str(f)
            ),
            value_threshold=0.0,
            chunksize=args.chunksize,
        )

        print("[Step04] Counting detected stratified gene families...", file=sys.stderr)

        gf_strat_count = chunk_count_detected(
            args.genefamilies,
            locked_samples,
            feature_filter=lambda f: "|" in str(f),
            value_threshold=0.0,
            chunksize=args.chunksize,
        )

        qc["DetectedUniRef90UnstratifiedCount"] = qc["sample_id"].map(gf_unstrat_count).astype("Int64")
        qc["DetectedUniRef90StratifiedCount"] = qc["sample_id"].map(gf_strat_count).astype("Int64")

    # Alias for simple downstream use.
    qc["GeneFamilyDetected"] = qc["DetectedUniRef90UnstratifiedCount"]

    # -------------------------------------------------------------------------
    # 8. Derived technical covariate
    # -------------------------------------------------------------------------
    qc["log1p_GeneFamily_UNMAPPED_CPM"] = np.log1p(qc["GeneFamily_UNMAPPED_CPM"].astype(float))

    # -------------------------------------------------------------------------
    # 9. Save combined QC metrics
    # -------------------------------------------------------------------------
    qc.to_csv(os.path.join(outdir, "combined_qc_metrics.tsv"), sep="\t", index=False)

    # -------------------------------------------------------------------------
    # 10. Group comparison of QC metrics
    # -------------------------------------------------------------------------
    qc_metrics = [
        "SpeciesDetected",
        "PathwayDetected",
        "PathCoverageDetected",
        "PathCoverageGE0_5",
        "GeneFamilyDetected",
        "DetectedUniRef90UnstratifiedCount",
        "DetectedUniRef90StratifiedCount",
        "Pathway_UNMAPPED_CPM",
        "Pathway_UNINTEGRATED_CPM",
        "GeneFamily_UNMAPPED_CPM",
        "log1p_GeneFamily_UNMAPPED_CPM",
    ]

    qc_numeric = qc.copy()
    for c in qc_metrics:
        if c in qc_numeric.columns:
            qc_numeric[c] = pd.to_numeric(qc_numeric[c], errors="coerce")

    qc_group = group_compare_qc(qc_numeric, qc_metrics)
    qc_group.to_csv(os.path.join(outdir, "qc_group_comparison.tsv"), sep="\t", index=False)

    qc_spearman = spearman_qc_report(qc_numeric, [c for c in qc_metrics if c in qc_numeric.columns])
    qc_spearman.to_csv(os.path.join(outdir, "qc_spearman_report.tsv"), sep="\t", index=False)

    # -------------------------------------------------------------------------
    # 11. Run info
    # -------------------------------------------------------------------------
    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"Locked samples: {len(locked_samples)}")
    run_info.append("Group counts:")
    for _, row in group_counts.iterrows():
        run_info.append(f"  {row['group']}: {row['n']}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step04] Done.", file=sys.stderr)
    print(f"[Step04] Output directory: {outdir}", file=sys.stderr)
    print(group_counts.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()