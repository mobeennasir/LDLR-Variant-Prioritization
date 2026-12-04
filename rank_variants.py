import pandas as pd
import argparse
import sys

parser = argparse.ArgumentParser(description='Strict Pathogenicity Filtering')
parser.add_argument('--input', required=True, help='Raw annotated CSV')
parser.add_argument('--output', required=True, help='Top candidates CSV')
args = parser.parse_args()

print(f"Filtering {args.input} for pathogenic thresholds...")
try:
    df = pd.read_csv(args.input)
except FileNotFoundError:
    print(f"Error: Could not find {args.input}")
    sys.exit(1)

df['gnomAD_Freq'] = pd.to_numeric(df['gnomAD_Freq'], errors='coerce')
df['SIFT_Score'] = pd.to_numeric(df['SIFT_Score'], errors='coerce')
df['PolyPhen_Score'] = pd.to_numeric(df['PolyPhen_Score'], errors='coerce')

# BUG FIX (Dec 2026): a missing gnomAD frequency used to be coded as 0 with
# .fillna(0), so "no frequency returned" was reported as "absent from gnomAD".
# Missing is UNKNOWN, not zero. NaN fails the comparison below, so variants
# with no returned frequency are now excluded instead of passing as rare.
n_missing_gnomad = int(df['gnomAD_Freq'].isna().sum())
if n_missing_gnomad:
    print(f"Note: {n_missing_gnomad} variants had no gnomAD frequency returned and were excluded (not counted as absent).")

rare_mask = df['gnomAD_Freq'] < 0.0001
sift_mask = df['SIFT_Score'] < 0.05
polyphen_mask = df['PolyPhen_Score'] > 0.90

top_candidates = df[rare_mask & sift_mask & polyphen_mask].copy()
# BUG FIX (Dec 2026): the old sort ranked by PolyPhen-2 only with pandas'
# default unstable quicksort, so the 25 variants tied at PolyPhen 1.000 /
# SIFT 0.000 came out in an arbitrary order and the "top five" were simply
# the first five rows. Pre-specified, deterministic tie-break: highest
# PolyPhen-2, then lowest SIFT, then lowest genomic position.
top_candidates = top_candidates.sort_values(
    by=['PolyPhen_Score', 'SIFT_Score', 'Chromosome', 'Position'],
    ascending=[False, True, True, True], kind='mergesort')
top_candidates.to_csv(args.output, index=False)

print(f"Isolated {len(top_candidates)} highly pathogenic variants. Saved to {args.output}")
