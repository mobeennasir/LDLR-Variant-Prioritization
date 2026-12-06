#!/bin/bash
# Stop at the first failed step instead of running on with stale or missing
# files and printing a misleading "PIPELINE COMPLETE" (Dec 2026: the run that
# failed at step 3 went on to print success for steps 4-6 on empty files).
set -e

# Ensure correct usage
if [ "$#" -ne 4 ]; then
    echo "Usage: ./run_pipeline.sh <clinvar.vcf.gz> <GENE_NAME> <CHROMOSOME> <UNIPROT_ID>"
    echo "Example: ./run_pipeline.sh clinvar.vcf.gz LDLR 19 P01130"
    exit 1
fi

VCF=$1
GENE=$2
CHROM=$3
UNIPROT=$4

echo "=========================================================="
echo " Starting End-to-End VUS Pipeline for $GENE (Chr $CHROM)"
echo "=========================================================="

# STEP 1: Genomic Extraction
echo -e "\n[1/6] Extracting VUS from ClinVar..."
bcftools view $VCF | bcftools filter -i "(INFO/GENEINFO ~ \"^${GENE}:\" || INFO/GENEINFO ~ \"[|]${GENE}:\") && INFO/CLNSIG=\"Uncertain_significance\"" > ${GENE}_vus_only.vcf
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' ${GENE}_vus_only.vcf > ${GENE}_targets.txt
echo "Extracted strictly anchored raw targets to ${GENE}_targets.txt"

# STEP 2: API Annotation
echo -e "\n[2/6] Fetching API Annotations (SIFT, PolyPhen, gnomAD)..."
python annotate_gene.py --input ${GENE}_targets.txt --output ${GENE}_annotated_vus.csv

# STEP 3: gnomAD Frequencies (direct lookup)
# NOTE (Dec 2026): the Ensembl VEP REST API returns no allele frequencies for
# these variants, so annotate_gene.py leaves gnomAD_Freq empty for all of them.
# gnomad_fill.py queries gnomAD itself and fills the column (verified absent
# variants get 0.0 with a gnomad_found flag), so the rarity filter can run.
echo -e "\n[3/6] Filling gnomAD Frequencies (direct gnomAD lookup)..."
python gnomad_fill.py --input ${GENE}_annotated_vus.csv --output ${GENE}_annotated_vus_gnomad.csv

# STEP 4: Pathogenic Filtering
echo -e "\n[4/6] Applying Clinical Filters..."
python rank_variants.py --input ${GENE}_annotated_vus_gnomad.csv --output top_${GENE}_candidates.csv

# STEP 5: Mapping Biological Domains
echo -e "\n[5/6] Mapping Biological Domains..."
python map_domains.py --input top_${GENE}_candidates.csv --uniprot $UNIPROT > ${GENE}_final_report.txt
cat ${GENE}_final_report.txt

# STEP 6: Downloading AlphaFold Structure
echo -e "\n[6/6] Downloading AlphaFold Structure..."
python download_structure.py --uniprot $UNIPROT --output ${GENE}_structure.cif

echo -e "\n=========================================================="
echo " PIPELINE COMPLETE."
echo " 1. Review biological context in: ${GENE}_final_report.txt"
echo " 2. Load ${GENE}_structure.cif into PyMOL for visualization."
echo "=========================================================="
