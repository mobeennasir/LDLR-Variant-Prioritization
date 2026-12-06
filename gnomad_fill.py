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
        # A 429 (rate limit) needs a real pause, not a few seconds — and
        # hammering straight back is what keeps the limit in place.
        time.sleep(60 if last_status == 429 else 5 * (attempt + 1))
    raise RuntimeError(f"gnomAD query failed after {retries} attempts "
                       f"(last HTTP {last_status})")


def fetch_with_fallback(variant_ids):
    """Fetch one batch, falling back to one-by-one on failure.

    Returns a list of (af, found, ok) per variant, in input order:
      ok=True, found=True  -> variant in gnomAD, af is its combined AF
      ok=True, found=False -> variant verified absent, af is 0.0
      ok=False             -> lookup failed, af is NaN (missing, NOT absent)
    A failed lookup must never be recorded as absent, so it comes back as
    NaN and the filter excludes it, with a warning printed.
    """
    try:
        data = fetch_batch(variant_ids)
    except RuntimeError:
        # One more chance for the whole batch after a real pause (a rate
        # limit clears in about a minute); going straight to singles while
        # rate-limited just fires 25 more requests into the same limit.
        print("  [Warning] batch failed, waiting 60 s and retrying the whole batch once...",
              file=sys.stderr)
        time.sleep(60)
        try:
            data = fetch_batch(variant_ids, retries=2)
        except RuntimeError:
            print("  [Warning] batch still failing, retrying variants one by one...",
                  file=sys.stderr)
            out = []
            for vid in variant_ids:
                try:
                    single = fetch_batch([vid], retries=2)
                    entry = (single.get("data") or {}).get("v0")
                    af, is_found = combined_af(entry)
                    out.append((af, is_found, True))
                except RuntimeError:
                    print(f"  [Warning] could not fetch {vid}, left as missing",
                          file=sys.stderr)
                    out.append((float("nan"), False, False))
            return out
    payload = data.get("data") or {}
    out = []
    for i in range(len(variant_ids)):
        af, is_found = combined_af(payload.get(f"v{i}"))
        out.append((af, is_found, True))
    return out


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
    n_failed = 0
    n_batches = (len(variant_ids) + args.batch - 1) // args.batch
    for b in range(n_batches):
        chunk = variant_ids[b * args.batch:(b + 1) * args.batch]
        for af, is_found, ok in fetch_with_fallback(chunk):
            freqs.append(af)
            found.append(is_found)
            if not ok:
                n_failed += 1
        print(f"--> gnomAD batch {b + 1}/{n_batches} done "
              f"({min((b + 1) * args.batch, len(variant_ids))}/{len(variant_ids)} variants)")
        time.sleep(2)

    df["gnomAD_Freq"] = freqs
    df["gnomad_found"] = found
    df.to_csv(args.output, index=False)
    n_found = sum(found)
    print(f"\nSuccess! Saved {args.output}")
    print(f"  {n_found}/{len(df)} variants found in gnomAD "
          f"({len(df) - n_found} verified absent, AF = 0.0)")
    if n_failed:
        print(f"  WARNING: {n_failed} variants could not be fetched (left as "
              f"missing, excluded by the filter) — re-run to fill them")


if __name__ == "__main__":
    main()
