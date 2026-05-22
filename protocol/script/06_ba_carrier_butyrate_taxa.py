    #!/usr/bin/env python3

"""
Step08. BA carrier ecology and butyrate-producer axis at taxa level

Purpose:
    Test whether centenarian gut microbiomes show selective enrichment of
    bile-acid-associated candidate carrier taxa, while showing depletion of
    classical butyrate-producing taxa.

Scientific context:
    Previous steps showed:
        Step05: reduced species richness in centenarians.
        Step07: robust functional streamlining in pathway contribution architecture.

    Step08 now asks:
        Against this streamlined background, are BA-associated candidate carrier
        taxa selectively enriched?
        Are butyrate-producer-associated taxa depleted?

Important interpretation boundary:
    This script uses MetaPhlAn taxa-level profiles only.
    Therefore, BA_Carrier_Balance is a candidate carrier ecology proxy.
    It does NOT prove increased isoalloLCA biosynthesis, 5AR, 3β-HSDH, 5BR,
    or bai gene abundance.

Inputs:
    1. Step04 QC manifest:
       combined_qc_metrics.tsv

    2. MetaPhlAn species table:
       merged_metaphlan_species.tsv

Outputs:
    04_bile_acid_butyrate_taxa/
        ba_butyrate_taxa_scores.tsv
        ba_butyrate_taxa_group_summary.tsv
        ba_butyrate_taxa_models.tsv
        ba_candidate_taxa_breakdown.tsv
        butyrate_candidate_taxa_breakdown.tsv
        candidate_taxa_detection_summary.tsv
        run_info.txt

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
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats


BA_CARRIER_GENERA = {
    "g__Odoribacter",
    "g__Alistipes",
    "g__Parabacteroides",
}

BA_CARRIER_SPECIES = {
    "s__Clostridium_scindens",
    "s__Eggerthella_lenta",
}

BUTYRATE_SPECIES = {
    "s__Faecalibacterium_prausnitzii",
    "s__Eubacterium_rectale",
    "s__Roseburia_intestinalis",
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
        "_profile",
        "_metaphlan",
        "_species",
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


def read_header(path):
    with open_text(path) as f:
        for line in f:
            if line.strip():
                return line.rstrip("\n").split("\t")
    raise ValueError(f"Cannot read header from {path}")


def parse_metaphlan_taxonomy(feature):
    """
    Parse a MetaPhlAn clade string.

    Example:
        k__Bacteria|p__Firmicutes|...|g__Faecalibacterium|s__Faecalibacterium_prausnitzii

    Returns:
        dict with genus and species.
    """
    feature = str(feature)
    parts = feature.split("|")

    genus = ""
    species = ""

    for p in parts:
        if p.startswith("g__"):
            genus = p
        elif p.startswith("s__"):
            species = p

    return genus, species


def is_species_feature(feature):
    feature = str(feature)
    return ("s__" in feature) and ("t__" not in feature)


def clean_species_name(feature):
    feature = str(feature)
    parts = feature.split("|")
    species_parts = [p for p in parts if p.startswith("s__")]
    if species_parts:
        return species_parts[-1]
    return feature


def read_metaphlan_species_table(path, locked_samples):
    """
    Read MetaPhlAn species table.

    Returns:
        taxa_info:
            species, genus, is_ba_carrier, is_butyrate_producer

        abund:
            rows = species
            columns = samples
            values = MetaPhlAn relative abundance, usually percentage
    """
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
    df["feature"] = df["feature"].astype(str)

    df = df[df["feature"].map(is_species_feature)].copy()

    parsed = df["feature"].map(parse_metaphlan_taxonomy)
    df["genus"] = [x[0] for x in parsed]
    df["species"] = [x[1] for x in parsed]
    df["species_clean"] = df["feature"].map(clean_species_name)

    df["is_ba_carrier"] = (
        df["genus"].isin(BA_CARRIER_GENERA)
        | df["species"].isin(BA_CARRIER_SPECIES)
    )

    df["is_butyrate_producer"] = df["species"].isin(BUTYRATE_SPECIES)

    values = df[wanted_raw].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    values.columns = [raw_to_sample[c] for c in wanted_raw]

    # Collapse duplicated normalized sample columns if any.
    values = values.T.groupby(level=0).first().T

    taxa_info = df[[
        "feature",
        "genus",
        "species",
        "species_clean",
        "is_ba_carrier",
        "is_butyrate_producer",
    ]].copy()

    values.insert(0, "species_clean", df["species_clean"].values)

    # Collapse duplicated species rows if any.
    abund = values.groupby("species_clean", as_index=True).sum()

    # Aggregate taxa_info accordingly.
    taxa_info = (
        taxa_info
        .groupby("species_clean", as_index=False)
        .agg(
            feature=("feature", "first"),
            genus=("genus", "first"),
            species=("species", "first"),
            is_ba_carrier=("is_ba_carrier", "max"),
            is_butyrate_producer=("is_butyrate_producer", "max"),
        )
    )

    ordered_samples = [s for s in locked_samples if s in abund.columns]
    abund = abund[ordered_samples]

    return taxa_info, abund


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


def calculate_scores(taxa_info, abund, qc, pseudocount, presence_threshold):
    """
    Calculate sample-level BA carrier and butyrate-producer metrics.
    """
    ba_species = taxa_info.loc[taxa_info["is_ba_carrier"], "species_clean"].tolist()
    butyrate_species = taxa_info.loc[taxa_info["is_butyrate_producer"], "species_clean"].tolist()

    ba_species = [s for s in ba_species if s in abund.index]
    butyrate_species = [s for s in butyrate_species if s in abund.index]

    all_species = abund.index.tolist()

    scores = []

    for sample in abund.columns:
        x = pd.to_numeric(abund[sample], errors="coerce").fillna(0.0)

        total_species_abund = float(x.sum())

        ba_x = x.loc[ba_species] if ba_species else pd.Series(dtype=float)
        but_x = x.loc[butyrate_species] if butyrate_species else pd.Series(dtype=float)

        ba_sum = float(ba_x.sum()) if len(ba_x) else 0.0
        but_sum = float(but_x.sum()) if len(but_x) else 0.0

        non_ba_sum = max(total_species_abund - ba_sum, 0.0)
        non_but_sum = max(total_species_abund - but_sum, 0.0)

        ba_richness = int((ba_x > presence_threshold).sum()) if len(ba_x) else 0
        but_richness = int((but_x > presence_threshold).sum()) if len(but_x) else 0

        ba_fraction = ba_sum / total_species_abund if total_species_abund > 0 else np.nan
        but_fraction = but_sum / total_species_abund if total_species_abund > 0 else np.nan

        ba_balance = np.log((ba_sum + pseudocount) / (non_ba_sum + pseudocount))
        but_balance = np.log((but_sum + pseudocount) / (non_but_sum + pseudocount))

        ba_to_butyrate_balance = np.log((ba_sum + pseudocount) / (but_sum + pseudocount))

        scores.append({
            "sample_id": sample,
            "TotalSpeciesRelativeAbundance": total_species_abund,

            "BA_Carrier_SumAbundance": ba_sum,
            "BA_Carrier_FractionOfSpeciesAbundance": ba_fraction,
            "BA_Carrier_Richness": ba_richness,
            "BA_Carrier_Balance": ba_balance,

            "ButyrateProducer_SumAbundance": but_sum,
            "ButyrateProducer_FractionOfSpeciesAbundance": but_fraction,
            "ButyrateProducer_Richness": but_richness,
            "ButyrateDepletionBalance": but_balance,

            "BA_to_Butyrate_Balance": ba_to_butyrate_balance,
        })

    scores = pd.DataFrame(scores)

    keep_cols = [
        "sample_id",
        "group",
        "GeneFamily_UNMAPPED_CPM",
        "log1p_GeneFamily_UNMAPPED_CPM",
    ]
    keep_cols = [c for c in keep_cols if c in qc.columns]

    scores = qc[keep_cols].merge(scores, on="sample_id", how="right")

    return scores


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


def candidate_breakdown(taxa_info, abund, qc, candidate_type, presence_threshold):
    """
    Per-candidate-taxon abundance and detection summary by group.
    """
    if candidate_type == "ba":
        species = taxa_info.loc[taxa_info["is_ba_carrier"], "species_clean"].tolist()
    elif candidate_type == "butyrate":
        species = taxa_info.loc[taxa_info["is_butyrate_producer"], "species_clean"].tolist()
    else:
        raise ValueError("candidate_type must be ba or butyrate")

    species = [s for s in species if s in abund.index]

    rows = []

    sample_group = qc.set_index("sample_id")["group"].to_dict()

    for sp in species:
        for group in ["Elderly", "Centenarian"]:
            samples = [s for s in abund.columns if sample_group.get(s) == group]
            x = pd.to_numeric(abund.loc[sp, samples], errors="coerce").fillna(0.0)

            rows.append({
                "candidate_type": candidate_type,
                "taxon": sp,
                "group": group,
                "n": len(x),
                "mean_abundance": float(x.mean()) if len(x) else np.nan,
                "median_abundance": float(x.median()) if len(x) else np.nan,
                "detected_fraction": float((x > presence_threshold).mean()) if len(x) else np.nan,
                "max_abundance": float(x.max()) if len(x) else np.nan,
            })

    return pd.DataFrame(rows)


def candidate_taxa_models(taxa_info, abund, qc, candidate_type):
    """
    Per candidate-taxon OLS models:
        abundance ~ group
        log1p(abundance) ~ group
    """
    if candidate_type == "ba":
        species = taxa_info.loc[taxa_info["is_ba_carrier"], "species_clean"].tolist()
    elif candidate_type == "butyrate":
        species = taxa_info.loc[taxa_info["is_butyrate_producer"], "species_clean"].tolist()
    else:
        raise ValueError("candidate_type must be ba or butyrate")

    species = [s for s in species if s in abund.index]

    rows = []

    base = qc[["sample_id", "group", "log1p_GeneFamily_UNMAPPED_CPM"]].copy()
    base["Centenarian"] = (base["group"] == "Centenarian").astype(float)

    for sp in species:
        if sp not in abund.index:
            continue

        values = pd.DataFrame({
            "sample_id": abund.columns,
            "abundance": pd.to_numeric(abund.loc[sp], errors="coerce").fillna(0.0).values,
        })

        dat = base.merge(values, on="sample_id", how="left")
        dat["abundance"] = dat["abundance"].fillna(0.0)
        dat["log1p_abundance"] = np.log1p(dat["abundance"])

        for metric in ["abundance", "log1p_abundance"]:
            X = pd.DataFrame({
                "Intercept": np.ones(dat.shape[0]),
                "Centenarian": dat["Centenarian"].values,
            })

            res = ols_hc3(
                y=dat[metric].values,
                X=X.values,
                coef_name="Centenarian",
                param_names=["Intercept", "Centenarian"],
            )

            rows.append({
                "candidate_type": candidate_type,
                "taxon": sp,
                "metric": metric,
                "model": "main__Score~Group",
                "term": "Centenarian_vs_Elderly",
                **res,
            })

            X_adj = pd.DataFrame({
                "Intercept": np.ones(dat.shape[0]),
                "Centenarian": dat["Centenarian"].values,
                "log1p_GeneFamily_UNMAPPED_CPM": dat["log1p_GeneFamily_UNMAPPED_CPM"].values,
            })

            res_adj = ols_hc3(
                y=dat[metric].values,
                X=X_adj.values,
                coef_name="Centenarian",
                param_names=[
                    "Intercept",
                    "Centenarian",
                    "log1p_GeneFamily_UNMAPPED_CPM",
                ],
            )

            rows.append({
                "candidate_type": candidate_type,
                "taxon": sp,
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

        for (candidate_type, metric, model), idx in out.groupby(
            ["candidate_type", "metric", "model"]
        ).groups.items():
            out.loc[idx, "q"] = bh_fdr(out.loc[idx, "p"].values)

    return out


def make_plots(scores, outdir):
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return

    plot_dir = os.path.join(outdir, "figures")
    os.makedirs(plot_dir, exist_ok=True)

    metrics = [
        "BA_Carrier_Balance",
        "BA_Carrier_Richness",
        "BA_Carrier_SumAbundance",
        "ButyrateDepletionBalance",
        "ButyrateProducer_SumAbundance",
        "BA_to_Butyrate_Balance",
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

        rng = np.random.default_rng(2026)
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

    parser.add_argument("--metaphlan", required=True)
    parser.add_argument("--qc-manifest", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--pseudocount", type=float, default=1e-6)
    parser.add_argument("--presence-threshold", type=float, default=0.0)
    parser.add_argument("--make-plots", action="store_true")

    args = parser.parse_args()

    outdir = os.path.join(args.outdir, "04_bile_acid_butyrate_taxa")
    os.makedirs(outdir, exist_ok=True)

    run_info = []
    run_info.append(f"Started: {datetime.now().isoformat()}")
    run_info.append(f"Command: {' '.join(sys.argv)}")
    run_info.append(f"pseudocount: {args.pseudocount}")
    run_info.append(f"presence_threshold: {args.presence_threshold}")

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

    taxa_info, abund = read_metaphlan_species_table(args.metaphlan, locked_samples)

    ba_taxa = taxa_info.loc[taxa_info["is_ba_carrier"], "species_clean"].tolist()
    but_taxa = taxa_info.loc[taxa_info["is_butyrate_producer"], "species_clean"].tolist()

    scores = calculate_scores(
        taxa_info=taxa_info,
        abund=abund,
        qc=qc,
        pseudocount=args.pseudocount,
        presence_threshold=args.presence_threshold,
    )

    metrics = [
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

    summary = group_summary(scores, metrics)
    models = fit_models(scores, metrics)

    ba_breakdown = candidate_breakdown(
        taxa_info=taxa_info,
        abund=abund,
        qc=qc,
        candidate_type="ba",
        presence_threshold=args.presence_threshold,
    )

    but_breakdown = candidate_breakdown(
        taxa_info=taxa_info,
        abund=abund,
        qc=qc,
        candidate_type="butyrate",
        presence_threshold=args.presence_threshold,
    )

    candidate_models = pd.concat([
        candidate_taxa_models(taxa_info, abund, qc, "ba"),
        candidate_taxa_models(taxa_info, abund, qc, "butyrate"),
    ], ignore_index=True)

    detection_summary = pd.concat([ba_breakdown, but_breakdown], ignore_index=True)

    scores.to_csv(
        os.path.join(outdir, "ba_butyrate_taxa_scores.tsv"),
        sep="\t",
        index=False,
    )

    summary.to_csv(
        os.path.join(outdir, "ba_butyrate_taxa_group_summary.tsv"),
        sep="\t",
        index=False,
    )

    models.to_csv(
        os.path.join(outdir, "ba_butyrate_taxa_models.tsv"),
        sep="\t",
        index=False,
    )

    ba_breakdown.to_csv(
        os.path.join(outdir, "ba_candidate_taxa_breakdown.tsv"),
        sep="\t",
        index=False,
    )

    but_breakdown.to_csv(
        os.path.join(outdir, "butyrate_candidate_taxa_breakdown.tsv"),
        sep="\t",
        index=False,
    )

    candidate_models.to_csv(
        os.path.join(outdir, "candidate_taxa_models.tsv"),
        sep="\t",
        index=False,
    )

    detection_summary.to_csv(
        os.path.join(outdir, "candidate_taxa_detection_summary.tsv"),
        sep="\t",
        index=False,
    )

    if args.make_plots:
        make_plots(scores, outdir)

    run_info.append(f"Finished: {datetime.now().isoformat()}")
    run_info.append(f"N locked samples: {len(locked_samples)}")
    run_info.append(f"N species rows after matching: {abund.shape[0]}")
    run_info.append(f"N BA carrier taxa detected in MetaPhlAn table: {len(ba_taxa)}")
    run_info.append("BA carrier taxa:")
    for x in ba_taxa:
        run_info.append(f"  {x}")
    run_info.append(f"N butyrate-producer taxa detected in MetaPhlAn table: {len(but_taxa)}")
    run_info.append("Butyrate-producer taxa:")
    for x in but_taxa:
        run_info.append(f"  {x}")

    with open(os.path.join(outdir, "run_info.txt"), "w") as f:
        f.write("\n".join(run_info) + "\n")

    print("[Step08] Done.", file=sys.stderr)
    print(f"[Step08] Output directory: {outdir}", file=sys.stderr)
    print(f"[Step08] BA carrier taxa detected: {len(ba_taxa)}", file=sys.stderr)
    print(f"[Step08] Butyrate-producer taxa detected: {len(but_taxa)}", file=sys.stderr)


if __name__ == "__main__":
    main()