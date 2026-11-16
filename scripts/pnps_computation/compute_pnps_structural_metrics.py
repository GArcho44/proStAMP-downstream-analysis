#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compute pN/pS and structural summaries from a very large SNV annotation table.

Key behavior:
- Structural summaries (rsa/dtl/dtppi) are computed from MISSENSE variants only
  for the original mean_* / frac_* outputs (preserved).
- Annotation column is 'rsa' (lowercase). If 'RSA' exists, it is auto-renamed to 'rsa'.

Inputs
------
1) Big annotation table (TSV/CSV), e.g. the merged "big_stage":
   Required columns:
     - gene_code (str or numeric -> coerced to string)
     - CHR (species code; numeric or string -> coerced to string)
     - Impact (expects "Missense_variant" or "Synonymous_variant")
   Optional (for structural summaries; if missing, summaries become NaN/0):
     - rsa (float; lowercase) or RSA, DTL (float), DTPPI (float)
2) genes.db.fasta : CDS sequences (coding strand) with headers containing gene_code ONLY.

Outputs
-------
- One TSV per requested grouping ('gene', 'species', 'species_gene'):
  <outdir>/pnps_<groupby>.tsv
    columns: group keys, N_muts, S_muts, N_sites, S_sites, pN, pS, pN_pS,
             n_snvs, mean_rsa, frac_DTL_lt16, frac_interface, mean_DTL, mean_DTPPI

Additional columns (NEW):
Means:
- mean_rsa_miss, mean_rsa_syn, mean_rsa_miss_over_syn
- mean_DTL_miss, mean_DTL_syn, mean_DTL_miss_over_syn
- mean_DTPPI_miss, mean_DTPPI_syn, mean_DTPPI_miss_over_syn

Medians (NEW):
- median_rsa_miss, median_rsa_syn, median_rsa_miss_over_syn
- median_DTL_miss, median_DTL_syn, median_DTL_miss_over_syn
- median_DTPPI_miss, median_DTPPI_syn, median_DTPPI_miss_over_syn

Notes:
- The original missense-only structural summary columns (mean_rsa/mean_DTL/mean_DTPPI, etc.)
  are preserved exactly as before.
- Medians are computed exactly by accumulating per-group value lists (can be memory heavy).
"""

import os
import re
import sys
import argparse
import gzip
import bz2
from collections import defaultdict

import numpy as np
import pandas as pd

# ---------- Genetic code & helpers ----------

GENETIC_CODE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
BASES = np.array(list("ACGT"))

def syn_sites_per_codon(codon: str) -> float:
    """Nei–Gojobori single-hit: number of synonymous sites (0..3 nucleotide sites)."""
    codon = codon.upper()
    if len(codon) != 3 or re.search(r"[^ACGT]", codon):
        return np.nan
    aa0 = GENETIC_CODE.get(codon)
    if aa0 is None or aa0 == "*":
        return np.nan
    s_sum = 0.0
    for pos in range(3):
        ref = codon[pos]
        syn = 0
        for b in BASES:
            b = b.item()
            if b == ref:
                continue
            newc = list(codon)
            newc[pos] = b
            aa1 = GENETIC_CODE.get("".join(newc))
            if aa1 == aa0:
                syn += 1
        s_sum += syn / 3.0
    return s_sum

def syn_sites_vec(codons):
    return np.array([syn_sites_per_codon(c) for c in codons], dtype=float)

# ---------- FASTA parsing (trim terminal stop & ignore ambiguous codons) ----------

def parse_fasta_sites(fasta_path, header_regex=None):
    """
    Parse CDS FASTA and compute S_sites and N_sites per gene_code.
    - Trims a terminal stop codon if present.
    - Ignores ambiguous codons (Ns etc.) instead of dropping the whole gene.
    header_regex: regex with a capturing group for gene_code (default '^>(\\S+)').
    Returns dict: gene_code -> (S_sites, N_sites, codon_len_kept)
    """
    hdr_re = re.compile(header_regex) if header_regex else re.compile(r'^>(\S+)')

    def opener(p):
        if p.endswith(".gz"):  return gzip.open(p, "rt")
        if p.endswith(".bz2"): return bz2.open(p, "rt")
        return open(p, "rt")

    sites = {}
    n_total = n_kept = n_trimstop = n_allamb = 0

    def flush_record(gid, buf):
        nonlocal n_total, n_kept, n_trimstop, n_allamb
        if gid is None:
            return
        n_total += 1
        seq = "".join(buf).upper()
        seq = re.sub(r"\s+", "", seq)
        L3 = (len(seq) // 3) * 3
        if L3 < 3:
            return
        seq = seq[:L3]
        codons = [seq[i:i+3] for i in range(0, L3, 3)]

        # Trim a terminal stop codon, if present
        if GENETIC_CODE.get(codons[-1]) == "*":
            codons = codons[:-1]
            if not codons:
                return
            n_trimstop += 1

        syn = syn_sites_vec(codons)
        mask = np.isfinite(syn)  # keep only clean codons
        if not np.any(mask):
            n_allamb += 1
            return

        S = float(np.sum(syn[mask]))
        kept = int(np.sum(mask))
        N = 3.0 * kept - S
        sites[gid] = (S, N, kept)
        n_kept += 1

    with opener(fasta_path) as fh:
        gid = None
        buf = []
        for line in fh:
            if line.startswith(">"):
                flush_record(gid, buf)
                m = hdr_re.search(line.rstrip())
                gid = m.group(1) if m else None
                buf = []
            else:
                buf.append(line.strip())
        flush_record(gid, buf)

    sys.stderr.write(
        f"  FASTA records: total={n_total}, kept={n_kept}, "
        f"trimmed_stop={n_trimstop}, all_ambiguous={n_allamb}\n"
    )
    return sites

# ---------- Chunked aggregation over the giant annotation table ----------

IMPACT_N = {"Missense_variant"}
IMPACT_S = {"Synonymous_variant"}

def _norm_key_arraylike(x):
    """Normalize group keys to pure Python types (str or tuple[str,...])."""
    if isinstance(x, tuple):
        return tuple(str(t) for t in x)
    return str(x)

def _extend_value_lists(group_key, subdf, value_series, field_name, agg_dict):
    """
    Minimal helper to accumulate per-group value lists for exact medians.
    subdf: dataframe containing group_key column.
    value_series: numeric series aligned with subdf index.
    field_name: key in accumulator dict that stores a python list.
    """
    if subdf.shape[0] == 0:
        return
    v = pd.to_numeric(value_series, errors="coerce")
    m = v.notna()
    if not np.any(m):
        return
    tmp = pd.DataFrame({group_key: subdf.loc[m, group_key], "__v__": v.loc[m]})
    g = tmp.groupby(group_key, observed=True)["__v__"].apply(list).to_dict()
    for k, vals in g.items():
        kk = _norm_key_arraylike(k)
        acc = agg_dict.get(kk)
        if acc is None:
            agg_dict[kk] = acc = {
                "N_muts":0, "S_muts":0, "n_snvs":0,
                "rsa_sum":0.0, "rsa_cnt":0,
                "DTL_sum":0.0, "DTL_cnt":0, "DTL_lt16_sum":0,
                "DTPPI_sum":0.0, "DTPPI_cnt":0, "IFACE_sum":0,
                "rsa_syn_sum":0.0, "rsa_syn_cnt":0,
                "DTL_syn_sum":0.0, "DTL_syn_cnt":0,
                "DTPPI_syn_sum":0.0, "DTPPI_syn_cnt":0,
                # NEW: value lists for medians
                "rsa_vals": [], "DTL_vals": [], "DTPPI_vals": [],
                "rsa_syn_vals": [], "DTL_syn_vals": [], "DTPPI_syn_vals": [],
            }
        acc[field_name].extend(vals)

def add_running(group_key, df_chunk, agg_dict):
    """
    Update running sums for counts and structural summaries.
    - Counts (N_muts/S_muts/n_snvs) use ALL rows.
    - Structural mean summaries:
        * missense: rsa/dtl/dtppi (+ DTL_lt16, interface)
        * synonymous: rsa/dtl/dtppi (NEW)
    - Structural medians (NEW): exact medians by accumulating per-group value lists.
    Robust to pandas index dtype quirks by converting groupby results to dicts.
    """
    # --- counts from ALL rows ---
    n_is_miss = df_chunk["Impact"].isin(IMPACT_N)
    n_is_syn  = df_chunk["Impact"].isin(IMPACT_S)

    tmp_counts = pd.DataFrame({
        group_key: df_chunk[group_key],
        "N_muts": n_is_miss.astype(np.int64),
        "S_muts": n_is_syn.astype(np.int64),
        "n_snvs": np.int64(1),
    })
    g_counts = tmp_counts.groupby(group_key, observed=True).sum(numeric_only=True)

    # --- structural summaries from MISSENSE rows only ---
    miss = df_chunk[n_is_miss].copy()
    has_rsa   = "rsa"   in miss.columns
    has_dtl   = "DTL"   in miss.columns
    has_dtppi = "DTPPI" in miss.columns

    cols = {group_key: miss[group_key]}
    if has_rsa:
        rsa = pd.to_numeric(miss["rsa"], errors="coerce")
        cols.update({"rsa_sum": rsa.fillna(0.0), "rsa_cnt": rsa.notna().astype(np.int64)})
    else:
        cols.update({"rsa_sum": 0.0, "rsa_cnt": 0})

    if has_dtl:
        dtl = pd.to_numeric(miss["DTL"], errors="coerce")
        cols.update({
            "DTL_sum": dtl.fillna(0.0),
            "DTL_cnt": dtl.notna().astype(np.int64),
            "DTL_lt16_sum": (dtl < 16).fillna(False).astype(np.int64),
        })
    else:
        cols.update({"DTL_sum": 0.0, "DTL_cnt": 0, "DTL_lt16_sum": 0})

    if has_dtppi:
        dtppi = pd.to_numeric(miss["DTPPI"], errors="coerce")
        cols.update({
            "DTPPI_sum": dtppi.fillna(0.0),
            "DTPPI_cnt": dtppi.notna().astype(np.int64),
            "IFACE_sum": (dtppi == 0).fillna(False).astype(np.int64),
        })
    else:
        cols.update({"DTPPI_sum": 0.0, "DTPPI_cnt": 0, "IFACE_sum": 0})

    g_struct = pd.DataFrame(cols).groupby(group_key, observed=True).sum(numeric_only=True)

    # --- structural summaries from SYNONYMOUS rows only (NEW means) ---
    syn = df_chunk[n_is_syn].copy()
    has_rsa_syn   = "rsa"   in syn.columns
    has_dtl_syn   = "DTL"   in syn.columns
    has_dtppi_syn = "DTPPI" in syn.columns

    cols_syn = {group_key: syn[group_key]}
    if has_rsa_syn:
        rsa_syn = pd.to_numeric(syn["rsa"], errors="coerce")
        cols_syn.update({"rsa_syn_sum": rsa_syn.fillna(0.0), "rsa_syn_cnt": rsa_syn.notna().astype(np.int64)})
    else:
        cols_syn.update({"rsa_syn_sum": 0.0, "rsa_syn_cnt": 0})

    if has_dtl_syn:
        dtl_syn = pd.to_numeric(syn["DTL"], errors="coerce")
        cols_syn.update({"DTL_syn_sum": dtl_syn.fillna(0.0), "DTL_syn_cnt": dtl_syn.notna().astype(np.int64)})
    else:
        cols_syn.update({"DTL_syn_sum": 0.0, "DTL_syn_cnt": 0})

    if has_dtppi_syn:
        dtppi_syn = pd.to_numeric(syn["DTPPI"], errors="coerce")
        cols_syn.update({"DTPPI_syn_sum": dtppi_syn.fillna(0.0), "DTPPI_syn_cnt": dtppi_syn.notna().astype(np.int64)})
    else:
        cols_syn.update({"DTPPI_syn_sum": 0.0, "DTPPI_syn_cnt": 0})

    g_struct_syn = pd.DataFrame(cols_syn).groupby(group_key, observed=True).sum(numeric_only=True)

    # ---- Convert to plain dicts to avoid .loc KeyErrors ----
    counts_dict = { _norm_key_arraylike(k): v for k, v in g_counts.to_dict(orient="index").items() }
    struct_dict = { _norm_key_arraylike(k): v for k, v in g_struct.to_dict(orient="index").items() }
    struct_syn_dict = { _norm_key_arraylike(k): v for k, v in g_struct_syn.to_dict(orient="index").items() }
    all_keys = set(counts_dict.keys()) | set(struct_dict.keys()) | set(struct_syn_dict.keys())

    # ---- Fold into accumulator ----
    for k in all_keys:
        acc = agg_dict.get(k)
        if acc is None:
            agg_dict[k] = acc = {
                "N_muts":0, "S_muts":0, "n_snvs":0,
                "rsa_sum":0.0, "rsa_cnt":0,
                "DTL_sum":0.0, "DTL_cnt":0, "DTL_lt16_sum":0,
                "DTPPI_sum":0.0, "DTPPI_cnt":0, "IFACE_sum":0,
                "rsa_syn_sum":0.0, "rsa_syn_cnt":0,
                "DTL_syn_sum":0.0, "DTL_syn_cnt":0,
                "DTPPI_syn_sum":0.0, "DTPPI_syn_cnt":0,
                # NEW: value lists for medians
                "rsa_vals": [], "DTL_vals": [], "DTPPI_vals": [],
                "rsa_syn_vals": [], "DTL_syn_vals": [], "DTPPI_syn_vals": [],
            }

        rc = counts_dict.get(k)
        if rc is not None:
            acc["N_muts"] += int(rc.get("N_muts", 0))
            acc["S_muts"] += int(rc.get("S_muts", 0))
            acc["n_snvs"] += int(rc.get("n_snvs", 0))

        rs = struct_dict.get(k)
        if rs is not None:
            acc["rsa_sum"]      += float(rs.get("rsa_sum", 0.0))
            acc["rsa_cnt"]      += int(rs.get("rsa_cnt", 0))
            acc["DTL_sum"]      += float(rs.get("DTL_sum", 0.0))
            acc["DTL_cnt"]      += int(rs.get("DTL_cnt", 0))
            acc["DTL_lt16_sum"] += int(rs.get("DTL_lt16_sum", 0))
            acc["DTPPI_sum"]    += float(rs.get("DTPPI_sum", 0.0))
            acc["DTPPI_cnt"]    += int(rs.get("DTPPI_cnt", 0))
            acc["IFACE_sum"]    += int(rs.get("IFACE_sum", 0))

        rsy = struct_syn_dict.get(k)
        if rsy is not None:
            acc["rsa_syn_sum"]   += float(rsy.get("rsa_syn_sum", 0.0))
            acc["rsa_syn_cnt"]   += int(rsy.get("rsa_syn_cnt", 0))
            acc["DTL_syn_sum"]   += float(rsy.get("DTL_syn_sum", 0.0))
            acc["DTL_syn_cnt"]   += int(rsy.get("DTL_syn_cnt", 0))
            acc["DTPPI_syn_sum"] += float(rsy.get("DTPPI_syn_sum", 0.0))
            acc["DTPPI_syn_cnt"] += int(rsy.get("DTPPI_syn_cnt", 0))

    # ---- NEW: accumulate value lists for exact medians (minimal add-on) ----
    # missense lists
    if has_rsa and miss.shape[0] > 0:
        _extend_value_lists(group_key, miss, miss["rsa"], "rsa_vals", agg_dict)
    if has_dtl and miss.shape[0] > 0:
        _extend_value_lists(group_key, miss, miss["DTL"], "DTL_vals", agg_dict)
    if has_dtppi and miss.shape[0] > 0:
        _extend_value_lists(group_key, miss, miss["DTPPI"], "DTPPI_vals", agg_dict)

    # synonymous lists
    if has_rsa_syn and syn.shape[0] > 0:
        _extend_value_lists(group_key, syn, syn["rsa"], "rsa_syn_vals", agg_dict)
    if has_dtl_syn and syn.shape[0] > 0:
        _extend_value_lists(group_key, syn, syn["DTL"], "DTL_syn_vals", agg_dict)
    if has_dtppi_syn and syn.shape[0] > 0:
        _extend_value_lists(group_key, syn, syn["DTPPI"], "DTPPI_syn_vals", agg_dict)

def finalize_df(agg_dict, sites_lookup, group_cols):
    """Turn running sums into a DataFrame and merge with site counts to compute pN/pS."""
    records = []
    for grp, a in agg_dict.items():
        rec = {}
        if isinstance(grp, tuple):
            for name, val in zip(group_cols, grp):
                rec[name] = val
            gene_code = grp[-1] if "gene_code" in group_cols else None
        else:
            rec[group_cols[0]] = grp
            gene_code = grp if group_cols[0] == "gene_code" else None

        S_sites = np.nan; N_sites = np.nan
        if gene_code is not None and gene_code in sites_lookup:
            S_sites, N_sites, _ = sites_lookup[gene_code]

        # Rates & ratio
        pN = a["N_muts"] / N_sites if (isinstance(N_sites, (int,float)) and np.isfinite(N_sites) and N_sites>0) else np.nan
        pS = a["S_muts"] / S_sites if (isinstance(S_sites, (int,float)) and np.isfinite(S_sites) and S_sites>0) else np.nan
        pnps = (pN / pS) if (isinstance(pS,(int,float)) and np.isfinite(pS) and pS>0) else np.nan

        # Structural summaries (MISSENSE-only) -- preserved
        mean_rsa = a["rsa_sum"] / a["rsa_cnt"] if a["rsa_cnt"] > 0 else np.nan
        mean_DTL = a["DTL_sum"] / a["DTL_cnt"] if a["DTL_cnt"] > 0 else np.nan
        mean_DTPPI = a["DTPPI_sum"] / a["DTPPI_cnt"] if a["DTPPI_cnt"] > 0 else np.nan
        frac_DTL_lt16 = a["DTL_lt16_sum"] / a["DTL_cnt"] if a["DTL_cnt"] > 0 else np.nan
        frac_interface = a["IFACE_sum"] / a["DTPPI_cnt"] if a["DTPPI_cnt"] > 0 else np.nan

        # NEW: SYNONYMOUS-only means + ratios
        mean_rsa_syn = a["rsa_syn_sum"] / a["rsa_syn_cnt"] if a["rsa_syn_cnt"] > 0 else np.nan
        mean_DTL_syn = a["DTL_syn_sum"] / a["DTL_syn_cnt"] if a["DTL_syn_cnt"] > 0 else np.nan
        mean_DTPPI_syn = a["DTPPI_syn_sum"] / a["DTPPI_syn_cnt"] if a["DTPPI_syn_cnt"] > 0 else np.nan

        mean_rsa_miss_over_syn = (mean_rsa / mean_rsa_syn) if (np.isfinite(mean_rsa) and np.isfinite(mean_rsa_syn) and mean_rsa_syn != 0) else np.nan
        mean_DTL_miss_over_syn = (mean_DTL / mean_DTL_syn) if (np.isfinite(mean_DTL) and np.isfinite(mean_DTL_syn) and mean_DTL_syn != 0) else np.nan
        mean_DTPPI_miss_over_syn = (mean_DTPPI / mean_DTPPI_syn) if (np.isfinite(mean_DTPPI) and np.isfinite(mean_DTPPI_syn) and mean_DTPPI_syn != 0) else np.nan

        # NEW: medians (exact from accumulated lists) + ratios
        median_rsa_miss = float(np.median(a["rsa_vals"])) if a.get("rsa_vals") else np.nan
        median_DTL_miss = float(np.median(a["DTL_vals"])) if a.get("DTL_vals") else np.nan
        median_DTPPI_miss = float(np.median(a["DTPPI_vals"])) if a.get("DTPPI_vals") else np.nan

        median_rsa_syn = float(np.median(a["rsa_syn_vals"])) if a.get("rsa_syn_vals") else np.nan
        median_DTL_syn = float(np.median(a["DTL_syn_vals"])) if a.get("DTL_syn_vals") else np.nan
        median_DTPPI_syn = float(np.median(a["DTPPI_syn_vals"])) if a.get("DTPPI_syn_vals") else np.nan

        median_rsa_miss_over_syn = (median_rsa_miss / median_rsa_syn) if (np.isfinite(median_rsa_miss) and np.isfinite(median_rsa_syn) and median_rsa_syn != 0) else np.nan
        median_DTL_miss_over_syn = (median_DTL_miss / median_DTL_syn) if (np.isfinite(median_DTL_miss) and np.isfinite(median_DTL_syn) and median_DTL_syn != 0) else np.nan
        median_DTPPI_miss_over_syn = (median_DTPPI_miss / median_DTPPI_syn) if (np.isfinite(median_DTPPI_miss) and np.isfinite(median_DTPPI_syn) and median_DTPPI_syn != 0) else np.nan

        rec.update({
            "N_muts": a["N_muts"], "S_muts": a["S_muts"],
            "N_sites": N_sites, "S_sites": S_sites,
            "pN": pN, "pS": pS, "pN_pS": pnps,
            "n_snvs": a["n_snvs"],
            "mean_rsa": mean_rsa,
            "frac_DTL_lt16": frac_DTL_lt16,
            "frac_interface": frac_interface,
            "mean_DTL": mean_DTL,
            "mean_DTPPI": mean_DTPPI,

            # NEW explicit miss/syn means + ratios
            "mean_rsa_miss": mean_rsa,
            "mean_rsa_syn": mean_rsa_syn,
            "mean_rsa_miss_over_syn": mean_rsa_miss_over_syn,

            "mean_DTL_miss": mean_DTL,
            "mean_DTL_syn": mean_DTL_syn,
            "mean_DTL_miss_over_syn": mean_DTL_miss_over_syn,

            "mean_DTPPI_miss": mean_DTPPI,
            "mean_DTPPI_syn": mean_DTPPI_syn,
            "mean_DTPPI_miss_over_syn": mean_DTPPI_miss_over_syn,

            # NEW medians + ratios
            "median_rsa_miss": median_rsa_miss,
            "median_rsa_syn": median_rsa_syn,
            "median_rsa_miss_over_syn": median_rsa_miss_over_syn,

            "median_DTL_miss": median_DTL_miss,
            "median_DTL_syn": median_DTL_syn,
            "median_DTL_miss_over_syn": median_DTL_miss_over_syn,

            "median_DTPPI_miss": median_DTPPI_miss,
            "median_DTPPI_syn": median_DTPPI_syn,
            "median_DTPPI_miss_over_syn": median_DTPPI_miss_over_syn,
        })
        records.append(rec)
    return pd.DataFrame.from_records(records)

# ---------- Main ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", required=True, help="Big annotation file (.tsv[.gz]/.csv[.gz])")
    ap.add_argument("--cds-fasta", required=True, help="CDS fasta with headers = gene_code")
    ap.add_argument("--header-regex", default=r'^>(\S+)', help="Regex to capture gene_code from FASTA header")
    ap.add_argument("--groupby", default="gene", help="Comma-separated: gene,species,species_gene")
    ap.add_argument("--sep", default=None, help="File separator: infer by extension if omitted")
    ap.add_argument("--chunksize", type=int, default=1_000_000)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # Precompute sites from CDS
    sys.stderr.write("Parsing CDS FASTA and computing N/S sites...\n")
    sites_lookup = parse_fasta_sites(args.cds_fasta, header_regex=args.header_regex)
    sys.stderr.write(f"  Loaded sites for {len(sites_lookup):,} genes\n")

    # Determine separator
    sep = args.sep
    if sep is None:
        sep = "\t" if args.annotations.endswith((".tsv", ".tsv.gz", ".tsv.bz2")) else ","

    # Columns to read (support rsa lowercase, auto-rename RSA->rsa if needed)
    usecols = ["gene_code", "CHR", "Impact", "rsa", "RSA", "DTL", "DTPPI"]
    dtype_map = {"gene_code": str, "CHR": str}

    sys.stderr.write("Streaming annotation table in chunks...\n")

    group_specs = []
    for gb in [g.strip() for g in args.groupby.split(",") if g.strip()]:
        if gb == "gene":
            group_specs.append(("gene", ["gene_code"]))
        elif gb == "species":
            group_specs.append(("species", ["CHR"]))
        elif gb == "species_gene":
            group_specs.append(("species_gene", ["CHR","gene_code"]))
        else:
            sys.stderr.write(f"  [!] Unknown groupby: {gb} (skipping)\n")

    agg = {name: defaultdict(dict) for name,_ in group_specs}

    reader = pd.read_csv(
        args.annotations,
        sep=sep,
        usecols=lambda c: c in usecols,
        chunksize=args.chunksize,
        low_memory=False,
        dtype=dtype_map
    )

    for i, chunk in enumerate(reader, 1):
        # Normalize column names: prefer 'rsa'; if only 'RSA' present, rename to 'rsa'
        if "rsa" not in chunk.columns and "RSA" in chunk.columns:
            chunk = chunk.rename(columns={"RSA": "rsa"})

        # enforce categories/strings
        if "Impact" in chunk.columns:
            chunk["Impact"] = chunk["Impact"].astype("category")
        if "gene_code" in chunk.columns:
            chunk["gene_code"] = chunk["gene_code"].astype(str).str.strip()
        if "CHR" in chunk.columns:
            chunk["CHR"] = chunk["CHR"].astype(str).str.strip()

        # Build grouping key column; tuples for multi-key
        for name, cols in group_specs:
            if len(cols) == 1:
                key_series = chunk[cols[0]]
            else:
                key_series = list(zip(*[chunk[c] for c in cols]))
            df_for_group = chunk.copy()
            df_for_group["__key__"] = key_series
            add_running("__key__", df_for_group, agg[name])

        if i % 5 == 0:
            sys.stderr.write(f"  processed ~{i*args.chunksize:,} rows...\n")

    # Finalize & write
    for name, cols in group_specs:
        sys.stderr.write(f"Finalizing {name}...\n")
        df_out = finalize_df(agg[name], sites_lookup, cols)
        front = cols + ["N_muts","S_muts","N_sites","S_sites","pN","pS","pN_pS",
                        "n_snvs","mean_rsa","frac_DTL_lt16","frac_interface","mean_DTL","mean_DTPPI",
                        # means
                        "mean_rsa_miss","mean_rsa_syn","mean_rsa_miss_over_syn",
                        "mean_DTL_miss","mean_DTL_syn","mean_DTL_miss_over_syn",
                        "mean_DTPPI_miss","mean_DTPPI_syn","mean_DTPPI_miss_over_syn",
                        # medians
                        "median_rsa_miss","median_rsa_syn","median_rsa_miss_over_syn",
                        "median_DTL_miss","median_DTL_syn","median_DTL_miss_over_syn",
                        "median_DTPPI_miss","median_DTPPI_syn","median_DTPPI_miss_over_syn"]
        keep = [c for c in front if c in df_out.columns] + [c for c in df_out.columns if c not in front]
        df_out = df_out[keep].sort_values("pN_pS", na_position="last")
        outpath = os.path.join(args.outdir, f"pnps_{name}.tsv")
        df_out.to_csv(outpath, sep="\t", index=False)
        sys.stderr.write(f"  wrote: {outpath} (n={len(df_out):,})\n")

if __name__ == "__main__":
    main()

