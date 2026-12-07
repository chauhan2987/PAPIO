#!/usr/bin/env bash
#------------------------------------------------------------------------------
# Author : Pankaj Chauhan
# Date   : 2026-11-12
# Purpose: Download the PAPIO demonstration FASTQs (ENA; HG002 from Novogene),
#          verify their MD5 checksums, and write ready-to-use samplesheets.
#
#   DNA (SEQC2 WES, Agilent SureSelect V6+UTR):
#     SRR7890883  HCC1395   tumor  -> sample_type DT
#     SRR7890874  HCC1395BL normal  -> sample_type DN
#   RNA (bulk RNA-seq):
#     SRR9134735  HCC1395            -> sample_type RN
#   Germline benchmark (optional, --hg002; Novogene, Agilent SureSelect V6):
#     HG002_novogene_wes_18g_rep1        -> sample_type DN (about 36 GB)
#
# Usage  : bash download_demo_fastq.sh [--hg002] <out_dir> [patient_id] [rna_patient_id]
#          patient_id defaults to 'valid1' (tumor and normal share it, which is
#          how PAPIO pairs them: <patient_id>_T / _N). The RNA is a separate study
#          and gets its own patient_id, 'rna' by default (<rna_patient_id>_R).
#
# Output : <out_dir>/fastq/                   FASTQs (set params.fastq_root here)
#          <out_dir>/samplesheets/dna_somatic.csv   tumor + normal
#          <out_dir>/samplesheets/dna_germline.csv  normal only
#          <out_dir>/samplesheets/rna_fusion.csv    RNA
#          <out_dir>/samplesheets/hg002_germline.csv  HG002 (with --hg002)
#
# Needs  : curl, wget, md5sum. Re-running is safe: finished files whose MD5
#          matches are skipped, partial files are resumed.
#------------------------------------------------------------------------------
set -euo pipefail

###### GLOBAL VARIABLES
HG002=0
ARGS=()
for a in "$@"; do
    case "$a" in
        --hg002) HG002=1 ;;
        *)       ARGS+=("$a") ;;
    esac
done
OUT_DIR=${ARGS[0]:?usage: download_demo_fastq.sh [--hg002] <out_dir> [patient_id] [rna_patient_id]}
PATIENT_ID=${ARGS[1]:-valid1}
RNA_PATIENT_ID=${ARGS[2]:-rna}
FASTQ_DIR="${OUT_DIR}/fastq"
SHEET_DIR="${OUT_DIR}/samplesheets"
ENA_API="https://www.ebi.ac.uk/ena/portal/api/filereport"
HEADER="patient_id,sex,tumor_type,batch,sample_type,run_num,flowcell,lane_num,chunk,read1,read2"   # as README "Samplesheets"

## run_accession  sample_type  sex (0 female)  tumor_type  batch
RUNS="SRR7890883 DT 0 BRCA IL_1
SRR7890874 DN 0 BRCA IL_1
SRR9134735 RN 0 BRCA IL_1"

## HG002 exome (Novogene demonstration data; not in ENA): url  md5 (from the Novogene MD5 file)
NOVO="https://hweu-ld.oss-eu-west-1.aliyuncs.com/demo"
HG002_FILES="${NOVO}/20190605124639/HG002_novogene_wes_18g_rep1_R1.fq.gz e5b9d4718532b901b461d3424b0b215f
${NOVO}/20190605124722/HG002_novogene_wes_18g_rep1_R2.fq.gz e46f53a0cf62fd8b9634a6a1493ed667"

mkdir -p "$FASTQ_DIR" "$SHEET_DIR"

#------------------------------------------------------------------------------
##### Functions

## Function to fetch "url<TAB>md5" lines (one per FASTQ) for a run from ENA
ena_files() {
    curl -sS --fail --retry 3 \
        "${ENA_API}?accession=$1&result=read_run&fields=run_accession,fastq_ftp,fastq_md5&format=tsv" \
    | awk -F'\t' 'NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
                  { n=split($h["fastq_ftp"],u,";"); split($h["fastq_md5"],m,";");
                    for (i=1;i<=n;i++) print u[i] "\t" m[i] }'
}

## Function to download one file and verify its MD5
fetch_verified() {
    local url=$1 md5=$2 dest
    dest="${FASTQ_DIR}/$(basename "$1")"
    if [ -s "$dest" ] && [ "$(md5sum "$dest" | cut -d' ' -f1)" = "$md5" ]; then
        echo "  ok (already present): $(basename "$dest")"
        return 0
    fi
    case "$url" in http*) ;; *) url="https://${url}" ;; esac   # ENA gives host/path only
    wget -c -q --show-progress -O "$dest" "$url"
    if [ "$(md5sum "$dest" | cut -d' ' -f1)" != "$md5" ]; then
        echo "ERROR: MD5 mismatch for $dest - delete it and re-run." >&2
        exit 1
    fi
    echo "  ok (downloaded + MD5 verified): $(basename "$dest")"
}

#------------------------------------------------------------------------------
##### Main Script

echo "$HEADER" > "${SHEET_DIR}/dna_somatic.csv"
echo "$HEADER" > "${SHEET_DIR}/dna_germline.csv"
echo "$HEADER" > "${SHEET_DIR}/rna_fusion.csv"

while read -r RUN TYPE SEX TUMOR BATCH; do
    echo "== ${RUN} (${TYPE})"
    FILES=$(ena_files "$RUN")
    [ -n "$FILES" ] || { echo "ERROR: ENA returned no FASTQ for ${RUN}" >&2; exit 1; }

    R1=""; R2=""
    while IFS=$'\t' read -r URL MD5; do
        fetch_verified "$URL" "$MD5"
        case "$URL" in
            *_1.fastq.gz) R1=$(basename "$URL") ;;
            *_2.fastq.gz) R2=$(basename "$URL") ;;
            *.fastq.gz)   [ -z "$R1" ] && R1=$(basename "$URL") ;;   # single-end
        esac
    done <<< "$FILES"

    ## DNA arm requires paired-end reads; RNA accepts single-end
    if [ "$TYPE" != "RN" ] && [ -z "$R2" ]; then
        echo "ERROR: ${RUN} is not paired-end; the DNA arm needs read1 + read2." >&2
        exit 1
    fi

    ## flowcell/run/lane are not in SRA metadata: the run accession is used as the
    ## flowcell so read groups stay unique; one lane, one chunk per run.
    ROW="${PATIENT_ID},${SEX},${TUMOR},${BATCH},${TYPE},${RUN},${RUN},1,001,${R1},${R2}"
    case "$TYPE" in
        DT) echo "$ROW" >> "${SHEET_DIR}/dna_somatic.csv" ;;
        DN) echo "$ROW" >> "${SHEET_DIR}/dna_somatic.csv"
            echo "$ROW" >> "${SHEET_DIR}/dna_germline.csv" ;;
        RN) echo "${RNA_PATIENT_ID}${ROW#"${PATIENT_ID}"}" >> "${SHEET_DIR}/rna_fusion.csv" ;;
    esac
done <<< "$RUNS"

## HG002 germline benchmark sample (optional)
if [ "$HG002" = 1 ]; then
    echo "== HG002 (Novogene WES, rep1)"
    while read -r URL MD5; do fetch_verified "$URL" "$MD5"; done <<< "$HG002_FILES"
    { echo "$HEADER"
      echo "hg002,1,NA,NOVO_1,DN,HG002_rep1,HG002_rep1,1,001,HG002_novogene_wes_18g_rep1_R1.fq.gz,HG002_novogene_wes_18g_rep1_R2.fq.gz"
    } > "${SHEET_DIR}/hg002_germline.csv"     # as README "Samplesheets"
fi

echo
echo "Done."
echo "  params.fastq_root      : $(CDPATH='' builtin cd "$FASTQ_DIR" >/dev/null && builtin pwd -P)"
echo "  params.dna_samplesheet : $(CDPATH='' builtin cd "$SHEET_DIR" >/dev/null && builtin pwd -P)/dna_somatic.csv   (germline: dna_germline.csv$( [ "$HG002" = 1 ] && echo '; HG002: hg002_germline.csv'))"
echo "  params.rna_samplesheet : $(CDPATH='' builtin cd "$SHEET_DIR" >/dev/null && builtin pwd -P)/rna_fusion.csv"