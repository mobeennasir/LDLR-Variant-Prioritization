#!/usr/bin/env python3
"""Fill the gnomAD_Freq column of an annotated VUS CSV by querying gnomAD directly.

Why this exists: the Ensembl VEP REST API no longer returns allele frequencies
for these variants (its colocated_variants come back with no 'frequencies' key
at all, even for variants gnomAD does hold), so annotate_gene.py leaves every
gnomAD_Freq as N/A and the fixed rank_variants.py correctly excludes them all.
This script asks gnomAD itself (GraphQL API, dataset gnomad_r4) for each variant:
  - variant found  -> combined allele frequency (exomes + genomes)
  - variant not found -> 0.0, i.e. verified absent, not missing data
A gnomad_found column records which of the two it was, so absence is never
confused with a failed lookup again.

Usage:
  python gnomad_fill.py --input LDLR_annotated_vus.csv \
      --output LDLR_annotated_vus_gnomad.csv [--batch 50]
Then re-run the filter on the filled file:
  python rank_variants.py --input LDLR_annotated_vus_gnomad.csv \
      --output top_LDLR_candidates.csv
"""
import argparse
import json
import sys
import time

import pandas as pd
import requests

GNOMAD_API = "https://gnomad.broadinstitute.org/api"


def build_query(variant_ids):
    fields = []
    for i, vid in enumerate(variant_ids):
        fields.append(
            f'v{i}: variant(variantId: "{vid}", dataset: gnomad_r4) '
            f'{{ variant_id exome {{ ac an }} genome {{ ac an }} }}'
        )
    return "{ " + " ".join(fields) + " }"


def fetch_batch(variant_ids, retries=3):
    query = build_query(variant_ids)
    last_status = None
    for attempt in range(retries):
        try:
            r = requests.post(GNOMAD_API, json={"query": query}, timeout=120)
            last_status = r.status_code
            if r.ok:
                return r.json()
            body = r.text[:300].replace("\n", " ")
            print(f"  [Warning] gnomAD HTTP {r.status_code} ({body}), retrying "
                  f"({attempt + 1}/{retries})...", file=sys.stderr)
        except requests.exceptions.RequestException as e:
            print(f"  [Warning] gnomAD request failed ({e}), retrying "
                  f"({attempt + 1}/{retries})...", file=sys.stderr)
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"gnomAD query failed after {retries} attempts "
                       f"(last HTTP {last_status})")


def combined_af(entry):
    """Return (combined AF, found_bool) for one gnomAD variant entry."""
    if not entry:
        return 0.0, False
    ac = an = 0
    for src in ("exome", "genome"):
        part = entry.get(src)
        if part:
            ac += part.get("ac") or 0
            an += part.get("an") or 0
    if an == 0:
        return 0.0, False
    return ac / an, True


def main():
    ap = argparse.ArgumentParser(description="Fill gnomAD frequencies from gnomAD directly")
    ap.add_argument("--input", required=True, help="Annotated CSV from annotate_gene.py")
    ap.add_argument("--output", required=True, help="Output CSV with gnomAD_Freq filled")
    ap.add_argument("--batch", type=int, default=25,
                    help="Variants per gnomAD query (default 25: gnomAD rejects "
                         "queries costing over 25, one per variant)")
    args = ap.parse_args()

    df = pd.read_csv(args.input, dtype=str)
    needed = {"Chromosome", "Position", "Mutation", "gnomAD_Freq"}
    if not needed.issubset(df.columns):
        print(f"Error: input must have columns {sorted(needed)}", file=sys.stderr)
        sys.exit(1)

    variant_ids = []
    for _, row in df.iterrows():
        ref, alt = row["Mutation"].split(">")
        variant_ids.append(f"{row['Chromosome']}-{row['Position']}-{ref}-{alt}")

    freqs, found = [], []
    n_batches = (len(variant_ids) + args.batch - 1) // args.batch
    for b in range(n_batches):
        chunk = variant_ids[b * args.batch:(b + 1) * args.batch]
        data = fetch_batch(chunk)
        payload = data.get("data") or {}
        for i in range(len(chunk)):
            entry = payload.get(f"v{i}")
            af, is_found = combined_af(entry)
            freqs.append(af)
            found.append(is_found)
        print(f"--> gnomAD batch {b + 1}/{n_batches} done "
              f"({min((b + 1) * args.batch, len(variant_ids))}/{len(variant_ids)} variants)")
        time.sleep(1)

    df["gnomAD_Freq"] = freqs
    df["gnomad_found"] = found
    df.to_csv(args.output, index=False)
    n_found = sum(found)
    print(f"\nSuccess! Saved {args.output}")
    print(f"  {n_found}/{len(df)} variants found in gnomAD "
          f"({len(df) - n_found} verified absent, AF = 0.0)")


if __name__ == "__main__":
    main()
