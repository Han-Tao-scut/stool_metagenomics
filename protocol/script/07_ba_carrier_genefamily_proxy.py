#!/usr/bin/env python3

"""
Step09. BA carrier taxon-stratified gene-family proxy

Purpose:
    Test whether bile-acid-associated candidate carrier taxa contribute stronger
    taxon-stratified HUMAnN gene-family signals in centenarians.

Scientific context:
    Step05 showed reduced species richness in centenarians.
    Step07 showed robust functional streamlining.
    Step08 showed enrichment of BA-associated candidate carrier taxa and
    depletion of butyrate-producer taxa.

This Step09 asks:
    Do BA carrier taxa also contribute more stratified gene-family CPM signal?

Important interpretation boundary:
    This analysis uses HUMAnN stratified gene-family rows assigned to candidate
    BA carrier taxa.

    It is a taxon-stratified gene-family proxy.

    It does NOT prove enrichment of specific bile-acid enzymes such as:
        5AR
        3beta-HSDH
        5BR
        bai genes

Inputs:
    1. Step04 QC manifest:
       combined_qc_metrics.tsv

    2. HUMAnN gene-family CPM table:
       all_samples_genefamilies_cpm.tsv

Outputs:
    05_ba_carrier_genefamily_proxy/
        ba_carrier_taxon_stratified_genefamily_proxy.tsv
        ba_carrier_taxon_genefamily_breakdown.tsv
        ba_carrier_genefamily_proxy_group_summary.tsv
        ba_carrier_genefamily_proxy_models.tsv
        ba_carrier_top_genefamilies.tsv
        ba_carrier_taxa_detected_in_genefamilies.tsv
        run_info.txt

Main sample-level metrics:
    BA_Carrier_TaxonStratifiedGeneFamilyCPMSum
    BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount
    BA_Carrier_DistinctGeneFamilyDetectedCount

Models:
    Main:
        Score ~ Group

    Technical sensitivity:
        Score ~ Group + log1p(GeneFamily_UNMAPPED_CPM)

Direction:
    estimate > 0 means higher in Centenarian.
    estimate < 0 means lower in Centenarian.
"""

import argparse
import gzip
import os
import re
import sys
from collections import defaultdict
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats


BA_CARRIER_GENERA = {
    "g__Odoribacter",
    "g__Alistipes",
    "g__Parabacteroides",
}

BA_CARRIER_EXACT_SPECIES = {
    "s__Clostridium_scindens",
    "s__Eggerthella_lenta",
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


def parse_genefamily_stratified_feature(feature):
    """
    HUMAnN stratified gene-family rows usually look like:
        UniRef90_XXXX|g__Genus.s__Species
        UniRef90_XXXX|s__Species
        UniRef90_XXXX|unclassified

    Returns:
        gene_family, contributor
    """
    feature = str(feature)
    if "|" not in feature:
        return None, None

    gene_family, contributor = feature.split("|", 1)
    return gene_family.strip(), contributor.strip()


def extract_taxon_parts(contributor):
    """
    Extract genus/species labels from HUMAnN contributor string.

    Supports contributor patterns such as:
        g__Alistipes.s__Alistipes_putredinis
        s__Alistipes_putredinis
        g__Parabacteroides
    """
    contributor = str(contributor)

    genus = ""
    species = ""

    genus_matches = re.findall(r"g__[A-Za-z0-9_]+", contributor)
    species_matches = re.findall(r"s__[A-Za-z0-9_]+", contributor)

    if genus_matches:
        genus = genus_matches[-1]

    if species_matches:
        species = species_matches[-1]

    # If only species exists, infer genus from species prefix.
    if not genus and species:
        sp = species.replace("s__", "")
        if "_" in sp:
            inferred_genus = sp.split("_", 1)[0]
            genus = f"g__{inferred_genus}"

    return genus, species


def classify_ba_carrier_contributor(contributor):
    """
    Returns:
        is_ba_carrier
        matched_taxon
        match_type
        genus
        species
    """
    genus, species = extract_taxon_parts(contributor)

    if species in BA_CARRIER_EXACT_SPECIES:
        return True, species, "exact_species", genus, species

    if genus in BA_CARRIER_GENERA:
        # Prefer species-level label for breakdown if available.
        matched_taxon = species if species else genus
        return True, matched_taxon, "candidate_genus", genus, species

    return False, "", "", genus, species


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


def scan_ba_carrier_genefamilies(
    genefamilies_path,
    locked_samples,
    chunksize,
    detection_threshold,
    skip_distinct_counts,
):
    """
    Stream through HUMAnN gene-family CPM table and aggregate BA carrier
    taxon-stratified gene-family signal.

    Returns:
        sample_scores
        taxon_breakdown
        top_genefamilies
        detected_taxa
        run_counts
    """
    header = read_header(genefamilies_path)
    feature_col = header[0]
    raw_sample_cols = header[1:]
    raw_to_sample = {c: normalize_sample_name(c) for c in raw_sample_cols}

    wanted_raw = [c for c in raw_sample_cols if raw_to_sample[c] in locked_samples]
    if not wanted_raw:
        raise ValueError("No matching sample columns found in gene-family table.")

    usecols = [feature_col] + wanted_raw

    sample_sum = pd.Series(0.0, index=locked_samples, dtype="float64")
    sample_detected_count = pd.Series(0, index=locked_samples, dtype="int64")

    if skip_distinct_counts:
        sample_gene_sets = None
    else:
        sample_gene_sets = {s: set() for s in locked_samples}

    taxon_sum = defaultdict(lambda: pd.Series(0.0, index=locked_samples, dtype="float64"))
    taxon_count = defaultdict(lambda: pd.Series(0, index=locked_samples, dtype="int64"))

    top_dict = defaultdict(lambda: {"total_cpm": 0.0, "detected_observations": 0})

    n_rows_total = 0
    n_rows_stratified = 0
    n_rows_ba = 0
    chunks_seen = 0

    detected_taxa_meta = {}

    for chunk in pd.read_csv(
        genefamilies_path,
        sep="\t",
        usecols=usecols,
        chunksize=chunksize,
        low_memory=False,
    ):
        chunks_seen += 1
        chunk = chunk.rename(columns={feature_col: "feature"})
        chunk["feature"] = chunk["feature"].astype(str)

        n_rows_total += chunk.shape[0]

        strat_mask = chunk["feature"].str.contains("|", regex=False)
        chunk = chunk.loc[strat_mask].copy()

        n_rows_stratified += chunk.shape[0]

        if chunk.empty:
            continue

        parsed = chunk["feature"].map(parse_genefamily_stratified_feature)
        gene_family = [x[0] for x in parsed]
        contributor = [x[1] for x in parsed]

        classif = [classify_ba_carrier_contributor(c) for c in contributor]

        meta = pd.DataFrame({
            "gene_family": gene_family,
            "contributor": contributor,
            "is_ba_carrier": [x[0] for x in classif],
            "matched_taxon": [x[1] for x in classif],
            "match_type": [x[2] for x in classif],
            "genus": [x[3] for x in classif],
            "species": [x[4] for x in classif],
        })

        keep = meta["is_ba_carrier"].values
        if not np.any(keep):
            continue

        chunk = chunk.loc[keep].reset_index(drop=True)
        meta = meta.loc[keep].reset_index(drop=True)

        n_rows_ba += chunk.shape[0]

        data = chunk[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        data.columns = [raw_to_sample[c] for c in wanted_raw]

        # Collapse duplicated normalized sample columns if present.
        data = data.T.groupby(level=0).first().T
        data = data.reindex(columns=locked_samples, fill_value=0.0)

        # Sample-level CPM sum and detected count.
        sample_sum += data.sum(axis=0)
        sample_detected_count += (data > detection_threshold).sum(axis=0).astype("int64")

        # Distinct gene-family count per sample.
        if sample_gene_sets is not None:
            detected_bool = data > detection_threshold
            for sample in locked_samples:
                mask = detected_bool[sample].values
                if mask.any():
                    genes = meta.loc[mask, "gene_family"].dropna().unique()
                    sample_gene_sets[sample].update(genes)

        # Taxon-level breakdown.
        tmp_sum = pd.concat(
            [meta[["matched_taxon"]].reset_index(drop=True), data.reset_index(drop=True)],
            axis=1,
        )

        grouped_sum = tmp_sum.groupby("matched_taxon")[locked_samples].sum()

        tmp_count = pd.concat(
            [meta[["matched_taxon"]].reset_index(drop=True), (data > detection_threshold).astype(int).reset_index(drop=True)],
            axis=1,
        )

        grouped_count = tmp_count.groupby("matched_taxon")[locked_samples].sum()

        for taxon in grouped_sum.index:
            taxon_sum[taxon] += grouped_sum.loc[taxon]
            taxon_count[taxon] += grouped_count.loc[taxon].astype("int64")

        # Detected taxa metadata.
        for _, row in meta[["matched_taxon", "match_type", "genus", "species"]].drop_duplicates().iterrows():
            detected_taxa_meta[row["matched_taxon"]] = {
                "matched_taxon": row["matched_taxon"],
                "match_type": row["match_type"],
                "genus": row["genus"],
                "species": row["species"],
            }

        # Top gene-family aggregation.
        row_total = data.sum(axis=1).values
        row_detected_obs = (data > detection_threshold).sum(axis=1).values

        for i in range(meta.shape[0]):
            key = (meta.loc[i, "gene_family"], meta.loc[i, "matched_taxon"])
            top_dict[key]["total_cpm"] += float(row_total[i])
            top_dict[key]["detected_observations"] += int(row_detected_obs[i])

    # Sample-level table.
    sample_scores = pd.DataFrame({
        "sample_id": locked_samples,
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum": sample_sum.loc[locked_samples].values,
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount": sample_detected_count.loc[locked_samples].values,
    })

    if sample_gene_sets is None:
        sample_scores["BA_Carrier_DistinctGeneFamilyDetectedCount"] = np.nan
    else:
        sample_scores["BA_Carrier_DistinctGeneFamilyDetectedCount"] = [
            len(sample_gene_sets[s]) for s in locked_samples
        ]

    sample_scores["log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum"] = np.log1p(
        sample_scores["BA_Carrier_TaxonStratifiedGeneFamilyCPMSum"]
    )

    # Taxon breakdown.
    taxon_rows = []
    for taxon in sorted(taxon_sum.keys()):
        for sample in locked_samples:
            taxon_rows.append({
                "sample_id": sample,
                "matched_taxon": taxon,
                "taxon_gene_family_cpm_sum": float(taxon_sum[taxon].loc[sample]),
                "taxon_gene_family_detected_count": int(taxon_count[taxon].loc[sample]),
            })

    taxon_breakdown = pd.DataFrame(taxon_rows)

    # Top gene families.
    top_rows = []
    n_samples = len(locked_samples)

    for (gene_family, taxon), vals in top_dict.items():
        top_rows.append({
            "gene_family": gene_family,
            "matched_taxon": taxon,
            "total_cpm_all_samples": vals["total_cpm"],
            "mean_cpm_per_sample": vals["total_cpm"] / n_samples if n_samples else np.nan,
            "detected_observations": vals["detected_observations"],
        })

    top_genefamilies = pd.DataFrame(top_rows)
    if not top_genefamilies.empty:
        top_genefamilies = top_genefamilies.sort_values(
            ["total_cpm_all_samples", "detected_observations"],
            ascending=[False, False],
        )

    detected_taxa = pd.DataFrame(list(detected_taxa_meta.values()))
    if not detected_taxa.empty:
        detected_taxa = detected_taxa.sort_values(["matched_taxon"])

    run_counts = {
        "n_chunks_seen": chunks_seen,
        "n_rows_total": n_rows_total,
        "n_rows_stratified": n_rows_stratified,
        "n_rows_ba_carrier_matched": n_rows_ba,
        "n_detected_ba_taxa_in_genefamilies": detected_taxa.shape[0],
    }

    return sample_scores, taxon_breakdown, top_genefamilies, detected_taxa, run_counts


def summarize_taxon_breakdown_by_group(taxon_breakdown, qc):
    df = taxon_breakdown.merge(qc[["sample_id", "group"]], on="sample_id", how="left")

    summary = (
        df.groupby(["matched_taxon", "group"], as_index=False)
        .agg(
            n=("sample_id", "count"),
            mean_cpm_sum=("taxon_gene_family_cpm_sum", "mean"),
            median_cpm_sum=("taxon_gene_family_cpm_sum", "median"),
            mean_detected_count=("taxon_gene_family_detected_count", "mean"),
            median_detected_count=("taxon_gene_family_detected_count", "median"),
            detection_fraction=("taxon_gene_family_detected_count", lambda x: float((x > 0).mean())),
        )
    )

    return summary


def make_plots(scores, outdir):
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return

    plot_dir = os.path.join(outdir, "figures")
    os.makedirs(plot_dir, exist_ok=True)

    metrics = [
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
        "BA_Carrier_DistinctGeneFamilyDetectedCount",
    ]

    rng = np.random.default_rng(2026)

    for metric in metrics:
        if metric not in scores.columns:
            continue

        data = [
            scores.loc[scores["group"] == "Elderly", metric].dropna().values,
            scores.loc[scores["group"] == "Centenarian", metric].dropna().values,
        ]

        plt.figure(figsize=(4, 4))
        plt.boxplot(data, labels=["Elderly", "Centenarian"], showfliers=False)

        for xpos, vals in zip([1, 2], data):
            if len(vals) > 0:
                jitter = rng.normal(0, 0.04, size=len(vals))
                plt.scatter(np.full(len(vals), xpos) + jitter, vals, s=8, alpha=0.6)

        plt.ylabel(metric)
        plt.title(metric)
        plt.tight_layout()
        plt.savefig(os.path.join(plot_dir, f"{metric}.boxplot.pdf"))
        plt.savefig(os.path.join(plot_dir, f"{metric}.boxplot.png"), dpi=300)
        plt.close()


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--genefamilies", required=True)
    parser.add_argument("--qc-manifest", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--chunksize", type=int, default=50000)
    parser.add_argument("--detection-threshold", type=float, default=0.0)
    parser.add_argument("--skip-distinct-counts", action="store_true")
    parser.add_argument("--make-plots", action="store_true")
    parser.add_argument("--top-n", type=int, default=1000)

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "05_ba_carrier_genefamily_proxy")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"chunksize: {args.chunksize}")
    run_info.append(f"detection_threshold: {args.detection_threshold}")
    run_info.append(f"skip_distinct_counts: {args.skip_distinct_counts}")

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

    sample_scores, taxon_breakdown, top_genefamilies, detected_taxa, run_counts = scan_ba_carrier_genefamilies(
        genefamilies_path=args.genefamilies,
        locked_samples=locked_samples,
        chunksize=args.chunksize,
        detection_threshold=args.detection_threshold,
        skip_distinct_counts=args.skip_distinct_counts,
    )

    keep_cols = [
        "sample_id",
        "group",
        "GeneFamily_UNMAPPED_CPM",
        "log1p_GeneFamily_UNMAPPED_CPM",
    ]
    keep_cols = [c for c in keep_cols if c in qc.columns]

    scores = qc[keep_cols].merge(sample_scores, on="sample_id", how="left")

    metrics = [
        "BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "log1p_BA_Carrier_TaxonStratifiedGeneFamilyCPMSum",
        "BA_Carrier_TaxonStratifiedGeneFamilyDetectedCount",
        "BA_Carrier_DistinctGeneFamilyDetectedCount",
    ]

    if args.skip_distinct_counts:
        metrics = [m for m in metrics if m != "BA_Carrier_DistinctGeneFamilyDetectedCount"]

    summary = group_summary(scores, metrics)
    models = fit_models(scores, metrics)

    taxon_group_summary = summarize_taxon_breakdown_by_group(taxon_breakdown, qc)

    scores.to_csv(
        os.path.join(outdir, "ba_carrier_taxon_stratified_genefamily_proxy.tsv"),
        sep="\t",
        index=False,
    )

    taxon_breakdown.to_csv(
        os.path.join(outdir, "ba_carrier_taxon_genefamily_breakdown.tsv"),
        sep="\t",
        index=False,
    )

    taxon_group_summary.to_csv(
        os.path.join(outdir, "ba_carrier_taxon_genefamily_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    summary.to_csv(
        os.path.join(outdir, "ba_carrier_genefamily_proxy_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    models.to_csv(
        os.path.join(outdir, "ba_carrier_genefamily_proxy_models.tsv"),
        sep="\t",
        index=False,
    )

    if not top_genefamilies.empty:
        top_genefamilies.head(args.top_n).to_csv(
            os.path.join(outdir, "ba_carrier_top_genefamilies.tsv"),
            sep="\t",
            index=False,
        )
    else:
        top_genefamilies.to_csv(
            os.path.join(outdir, "ba_carrier_top_genefamilies.tsv"),
            sep="\t",
            index=False,
        )

    detected_taxa.to_csv(
        os.path.join(outdir, "ba_carrier_taxa_detected_in_genefamilies.tsv"),
        sep="\t",
        index=False,
    )

    if args.make_plots:
        make_plots(scores, outdir)

    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N locked samples: {len(locked_samples)}")

    for k, v in run_counts.items():
        run_info.append(f"{k}: {v}")

    run_info.append("Candidate BA carrier rule:")
    run_info.append(f"  genera: {', '.join(sorted(BA_CARRIER_GENERA))}")
    run_info.append(f"  exact species: {', '.join(sorted(BA_CARRIER_EXACT_SPECIES))}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step09] Done.", file=sys.stderr)
    print(f"[Step09] Output directory: {outdir}", file=sys.stderr)
    print(f"[Step09] BA carrier matched rows: {run_counts['n_rows_ba_carrier_matched']}", file=sys.stderr)
    print(f"[Step09] BA carrier taxa detected in gene-family table: {run_counts['n_detected_ba_taxa_in_genefamilies']}", file=sys.stderr)


if __name__ == "__main__":
    main()