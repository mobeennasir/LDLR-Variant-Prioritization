import pandas as pd
import requests
import json
import argparse
import time

parser = argparse.ArgumentParser()
parser.add_argument('--input', required=True, help='Top candidates CSV')
parser.add_argument('--uniprot', required=True, help='UniProt ID for domain boundaries')
args = parser.parse_args()

df = pd.read_csv(args.input)

if df.empty:
    print(f"No candidates in {args.input} — nothing to map.")
    print(f"{'Genomic_Pos':<15} {'Protein_Change':<18} {'Biological_Domain'}")
    print("-" * 75)
    exit(0)

# 1. Fetch gold-standard domain boundaries directly from UniProt
uniprot_url = f"https://rest.uniprot.org/uniprotkb/{args.uniprot}.json"
response = requests.get(uniprot_url)
domains = []

if response.ok:
    features = response.json().get('features', [])
    for f in features:
        if f.get('type') in ['Domain', 'Repeat', 'Region', 'Topological domain']:
            start = f.get('location', {}).get('start', {}).get('value')
            end = f.get('location', {}).get('end', {}).get('value')
            desc = f.get('description', f.get('type'))
            if start and end:
                domains.append({'start': int(start), 'end': int(end), 'desc': desc})
else:
    print("Failed to reach UniProt API.")
    exit(1)

# 2. Query Ensembl ONLY to translate Genomic POS to Protein POS
server = "https://rest.ensembl.org"
ext = "/vep/human/region"
headers = {"Content-Type": "application/json", "Accept": "application/json"}

print(f"{'Genomic_Pos':<15} {'Protein_Change':<18} {'Biological_Domain'}")
print("-" * 75)

# Take the top 5 candidates for the report
top_5 = df.head(5)
queries = [f"{row['Chromosome']}:{row['Position']}-{row['Position']}:1/{row['Mutation'].split('>')[1]}" for _, row in top_5.iterrows()]
payload = {"variants": queries}

try:
    res = requests.post(server+ext, headers=headers, data=json.dumps(payload), timeout=30)
    decoded = res.json()
    
    for var_data in decoded:
        if not isinstance(var_data, dict):
            # Ensembl returns an error object (not a list) when the query
            # fails — e.g. an empty variant list. Skip it, don't crash on .get().
            print(f"Warning: unexpected Ensembl response entry: {var_data}")
            continue
        input_str = var_data.get('input', '')
        genomic_pos = input_str.split(':')[1].split('-')[0] if ':' in input_str else '?'
        
        # BUG FIX (Dec 2026): the old code took transcript_consequences[0],
        # which is ENST00000252444.11. Its protein carries an 86-aa N-terminal
        # extension vs UniProt P01130, so its protein positions are +86 — and
        # the old code compared them directly against UniProt domain ranges,
        # mis-assigning the variants to LA repeats 3-5 instead of 1-3.
        # Fix: prefer the MANE Select transcript (ENST00000558518, same
        # numbering as UniProt P01130); otherwise convert the ENST position
        # by subtracting 86 before matching domains.
        consequences = var_data.get('transcript_consequences') or []
        if not consequences:
            print(f"{genomic_pos:<15} {'Unknown':<18} {'No transcript consequence returned'}")
            continue
        transcript = next(
            (t for t in consequences if t.get('transcript_id', '').startswith('ENST00000558518')),
            consequences[0])
        protein_start = transcript.get('protein_start')
        if protein_start and transcript.get('transcript_id', '').startswith('ENST00000252444'):
            protein_start = int(protein_start) - 86
        
        # Smart HGVS extraction/fallback
        hgvsp = transcript.get('hgvsp', '')
        if hgvsp:
            prot_change = hgvsp.split(':')[-1]
        else:
            aa = transcript.get('amino_acids', '')
            if aa and protein_start and '/' in aa:
                ref_aa, alt_aa = aa.split('/')
                prot_change = f"p.{ref_aa}{protein_start}{alt_aa}"
            else:
                prot_change = "Unknown"
        
        domain_name = "Intergenic / No Domain"
        if protein_start:
            p_loc = int(protein_start)
            # Check which UniProt boundary this amino acid falls inside
            matches = [d['desc'] for d in domains if d['start'] <= p_loc <= d['end']]
            if matches:
                domain_name = " | ".join(matches)
                
        print(f"{genomic_pos:<15} {prot_change:<18} {domain_name}")
except Exception as e:
    print(f"Error mapping variants: {e}")
