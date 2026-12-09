#!/usr/bin/env bash
#------------------------------------------------------------------------------
# Author : Pankaj Chauhan
# Date   : 2026-11-12
# Purpose: Build the PAPIO TEST BUNDLE that reviewers/users download to check
#          that every mode runs end to end on a normal Linux server, without
#          the full references. Run ONCE by the developer; upload the tarball
#          to Zenodo; setup.sh --test downloads it.
#
#   The bundle must stay small (under 200 MB) for Zenodo or a GitHub release:
#   indexes are NOT shipped (setup.sh --test builds the bwa-mem2 and STAR
#   indexes), and every resource is cut to the demo windows of make_demo_subset.sh.
#
#   reference/  demo chromosome: gzipped FASTA, .fai, .dict
#   resources/  GATK/gnomAD/ClinVar/somalier VCFs cut to the demo windows,
#               header contigs rewritten to match the cut reference
#   targets/    Ensembl exons overlapping the demo targets (the capture kit's own
#               coordinates are not shipped): BED, padded call regions,
#               interval_lists, 4 scatter shards; gene BED of the chromosome
#   vep_cache/  VEP 115 cache: the 1 Mb chunks and known variants of the windows
#   msi/        MSIsensor-pro sites inside the windows
#   ctat_mini/  CTAT genome library built from the reference-fusion partner
#               genes (+/- flank) only, without its STAR index. Repeat masking
#               (Dfam) and protein domains (Pfam) are taken from the full CTAT
#               library, so nothing is downloaded
#   fastq/ samplesheets/      demo reads from make_demo_subset.sh
#   params_templates/         filled in by setup.sh (@BUNDLE@ etc.)
#
#   NOT in the bundle (license or size): COSMIC, AnnotSV annotations,
#   FusionCatcher DB, Arriba blacklist (coordinates would not match the mini
#   RNA genome). The test params switch the dependent steps off.
#
# Usage  : bash make_test_bundle.sh <demo dir> <out dir>
#   <demo dir>  output folder of make_demo_subset.sh
#   <out dir>   where the bundle folder and its tarball are written (any folder)
# Needs  : singularity, the PAPIO containers, samtools/bcftools/tabix/bgzip
#          on PATH or via SIF_ALIGN. No internet.
#------------------------------------------------------------------------------
set -euo pipefail

###### GLOBAL VARIABLES
## README layout: genomics_pipeline/{nextflow,references,containers}; this script is in nextflow/scripts/
ROOT=$(CDPATH='' builtin cd "$(dirname "$0")/../.." >/dev/null && builtin pwd -P)
R=${ROOT}/references
BUNDLE_VERSION=1.0.0
DEMO_DIR=$(CDPATH='' builtin cd "${1:?usage: make_test_bundle.sh <demo dir> <out dir>}" && builtin pwd -P)    # output of make_demo_subset.sh
OUT_DIR=${2:?missing out dir}
mkdir -p "$OUT_DIR" && OUT_DIR=$(CDPATH='' builtin cd "$OUT_DIR" && builtin pwd -P)
BUNDLE_DIR=${OUT_DIR}/papio_test_bundle_v${BUNDLE_VERSION}
CPUS=8

## containers (same images the pipeline uses)
CONTAINER_DIR=${ROOT}/containers
## image names as the pipeline uses them (nextflow.config: container_<name> = '<file>.sif')
sif_of() { echo "${CONTAINER_DIR}/$(sed -nE "s/^[[:space:]]*container_${1}[[:space:]]*=[[:space:]]*'([^']+)'.*/\1/p" "${ROOT}/nextflow/nextflow.config" | head -1)"; }
SIF_ALIGN=$(sif_of align)              # samtools, bcftools, bwa-mem2
SIF_GATK=$(sif_of gatk)
SIF_MSI=$(sif_of msisensor)
SIF_STARFUSION=$(sif_of starfusion)    # STAR-Fusion with prep_genome_lib.pl
for f in "$SIF_ALIGN" "$SIF_GATK" "$SIF_MSI" "$SIF_STARFUSION"; do
    [ -s "$f" ] || { echo "ERROR: container not found: ${f}" >&2; exit 1; }
done
PREP_GENOME_LIB=/usr/local/src/STAR-Fusion/ctat-genome-lib-builder/prep_genome_lib.pl   # path inside SIF_STARFUSION

## full resources (your existing files)
REF_FASTA=${R}/genome/GRCh38.d1.vd1.fa
ENSEMBL_GTF=${R}/downloads/Homo_sapiens.GRCh38.115.gtf.gz   # Appendix A step 6.1 (setup.sh --full --keep-downloads keeps it)
VEP_CACHE_DIR=${R}/vep_cache                                # contains homo_sapiens/115_GRCh38/
VEP_CACHE_VERSION=115
CTAT_LIB=${R}/ctat/GRCh38_gencode_v44_CTAT_lib_Oct292023.plug-n-play/ctat_genome_lib_build_dir
## fusion annotations and filter rule: in the plug-n-play build folder, or in the .source folder
CTAT_FUSION_ANNOT_LIB=$(ls "${CTAT_LIB}/fusion_annot_lib.gz" "${R}/ctat/GRCh38_gencode_v44_CTAT_lib_Oct292023.source/fusion_annot_lib.gz" 2>/dev/null | head -1 || true)
CTAT_ANNOT_FILTER_RULE=$(ls "${CTAT_LIB}/AnnotFilterRule.pm" "${R}/ctat/GRCh38_gencode_v44_CTAT_lib_Oct292023.source/AnnotFilterRule.pm" 2>/dev/null | head -1 || true)
REF_FUSIONS=${DEMO_DIR}/demo_fusions.tsv                    # GENE5<TAB>GENE3, written by make_demo_subset.sh

## VCF resources to cut:  <bundle file name>  <full path>  (set the ClinVar date of your download)
VCFS="dbsnp.vcf.gz                ${R}/gatk/Homo_sapiens_assembly38.dbsnp138.vcf.gz
mills.vcf.gz                      ${R}/gatk/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
known_indels.vcf.gz               ${R}/gatk/Homo_sapiens_assembly38.known_indels.vcf.gz
hapmap.vcf.gz                     ${R}/gatk/hapmap_3.3.hg38.vcf.gz
omni.vcf.gz                       ${R}/gatk/1000G_omni2.5.hg38.vcf.gz
thousandg_snps.vcf.gz             ${R}/gatk/1000G_phase1.snps.high_confidence.hg38.vcf.gz
germline_resource.vcf.gz          ${R}/gatk/af-only-gnomad.hg38.vcf.gz
panel_of_normals.vcf.gz           ${R}/gatk/1000g_pon.hg38.vcf.gz
pileup_variants.vcf.gz            ${R}/gatk/small_exac_common_3.hg38.vcf.gz
somalier_sites.vcf.gz             ${R}/somalier/sites.hg38.vcf.gz
clinvar.vcf.gz                    ${R}/clinvar/clinvar_20261004.vcf.gz"

EXON_PAD=100        # call-region padding (bp), same as the full run
SCATTER_N=4
RNA_FLANK_BP=10000  # must match FLANK_BP used in make_demo_subset.sh
RNA_GAP_BP=500000   # Ns between partner regions on one chromosome; > fusion_readthrough_kb (200 kb), so partners are not flagged as read-through
MAX_FILE_MB=95      # GitHub refuses files over 100 MB
MAX_BUNDLE_MB=200   # whole tarball

#------------------------------------------------------------------------------
##### Functions

## Function to run a tool inside a container (plain `singularity exec`)
sx() { local sif=$1; shift; singularity exec --bind "$BIND" "$sif" "$@"; }

#------------------------------------------------------------------------------
##### Main Script
## folders the containers must see (the demo and out folders may lie outside the repository)
BIND=$(printf '%s\n' "$ROOT" "$DEMO_DIR" "$OUT_DIR" | LC_ALL=C sort -u | paste -sd, -)
## the bundle is public: local paths and the user name must not end up in any file
PRIV=$(printf '%s\n' "$ROOT" "$DEMO_DIR" "$OUT_DIR" "$HOME" "$(CDPATH='' builtin cd "$HOME" && builtin pwd -P)" "$(id -un)" | LC_ALL=C sort -u)

CHROM=$(awk -F'\t' '$1=="# chosen" {print $2}' "${DEMO_DIR}/demo_selection.tsv")
[ -n "$CHROM" ] || { echo "ERROR: no '# chosen' line in ${DEMO_DIR}/demo_selection.tsv" >&2; exit 1; }
echo "Test bundle v${BUNDLE_VERSION} for ${CHROM}"
mkdir -p "${BUNDLE_DIR}"/{reference,resources,targets/scatter,vep_cache,msi,ctat_mini,fastq,samplesheets,params_templates}
B=$BUNDLE_DIR
TMP="${B}/.tmp"; mkdir -p "$TMP"

## ---- 1. reference: demo chromosome only -------------------------------------
echo "== reference"
sx "$SIF_ALIGN" samtools faidx "$REF_FASTA" "$CHROM" > "${B}/reference/${CHROM}.fa"
sx "$SIF_ALIGN" samtools faidx "${B}/reference/${CHROM}.fa"
sx "$SIF_ALIGN" samtools dict -u "${CHROM}.fa" "${B}/reference/${CHROM}.fa" -o "${B}/reference/${CHROM}.dict"   # -u: no local path in UR:
WINDOWS="${DEMO_DIR}/demo_windows.bed"
[ -s "$WINDOWS" ] && [ -s "${DEMO_DIR}/demo_targets.bed" ] && [ -s "$REF_FUSIONS" ] || { echo "ERROR: run make_demo_subset.sh first (demo_windows.bed, demo_fusions.tsv)" >&2; exit 1; }

## ---- 2. VCF resources cut to the demo windows, header contigs = cut reference ----
echo "== resources"
while read -r NAME SRC; do
    [ -z "$NAME" ] && continue
    ## reheader --fai keeps only the cut reference's contig(s); it cannot read stdin
    ## --no-version: no ##bcftools_viewCommand header line (it would carry local paths)
    sx "$SIF_ALIGN" bcftools view --no-version -R "$WINDOWS" -Oz -o "${TMP}/cut.vcf.gz" "$SRC"
    ## no record in the windows: keep the chromosome's first 500 (an empty --custom VCF stops VEP)
    if [ "$(sx "$SIF_ALIGN" bcftools view -H "${TMP}/cut.vcf.gz" | awk 'END { print NR }')" -eq 0 ]; then
        { sx "$SIF_ALIGN" bcftools view --no-version -h "$SRC"
          sx "$SIF_ALIGN" bcftools view --no-version -H -r "$CHROM" "$SRC" | awk 'NR <= 500'; } | sx "$SIF_ALIGN" bgzip -c > "${TMP}/cut.vcf.gz"
    fi
    ## header lines with a local path or the user name (e.g. from an earlier bcftools run on the source) dropped
    sx "$SIF_ALIGN" bcftools view --no-version -h "${TMP}/cut.vcf.gz" | { grep -v -F "$PRIV" || true; } > "${TMP}/cut.hdr"
    sx "$SIF_ALIGN" bcftools reheader -h "${TMP}/cut.hdr" --fai "${B}/reference/${CHROM}.fa.fai" -o "${B}/resources/${NAME}" "${TMP}/cut.vcf.gz"
    sx "$SIF_ALIGN" tabix -f -p vcf "${B}/resources/${NAME}"
    n=$(sx "$SIF_ALIGN" bcftools view -H "${B}/resources/${NAME}" | awk 'END { print NR }')
    echo "  ${NAME}: ${n} records"
    [ "$n" -gt 0 ] || [ "$NAME" != clinvar.vcf.gz ] || { echo "ERROR: ClinVar has no record on ${CHROM} (VEP --custom fails on an empty VCF)" >&2; exit 1; }
done <<< "$VCFS"

## ---- 3. targets: Ensembl exons at the demo targets ---------------------------
## The demo targets (capture targets holding the demo variants) only choose the exons; the bundle
## ships Ensembl exon coordinates, not the capture kit's design. Per demo target: the overlapping
## exons of protein_coding / lncRNA transcripts, else of any transcript.
echo "== targets"
NUM=${CHROM#chr}
zcat -f "$ENSEMBL_GTF" \
| awk -F'\t' -v n="$NUM" -v c="$CHROM" 'BEGIN { OFS = "\t" }
    NR == FNR { k++; ts[k] = $2; te[k] = $3; next }
    $1 == n && $3 == "exon" {
        s = $4 - 1; e = $5
        pref = ($9 ~ /transcript_biotype "(protein_coding|lncRNA)"/)
        for (i = 1; i <= k; i++) if (s < te[i] && e > ts[i]) {
            if (pref) { p[i] = p[i] c OFS s OFS e "\n" } else { a[i] = a[i] c OFS s OFS e "\n" }
        }
    }
    END {
        for (i = 1; i <= k; i++) {
            if (i in p) printf "%s", p[i]; else if (i in a) printf "%s", a[i]; else miss++
        }
        print miss + 0 > "/dev/stderr"
    }' <(cut -f1-3 "${DEMO_DIR}/demo_targets.bed") - 2> "${TMP}/targets_missed.txt" \
| LC_ALL=C sort -k1,1 -k2,2n -u \
| awk 'BEGIN{OFS="\t"} NR==1 {c=$1; s=$2; e=$3; next}
       $2 <= e { if ($3 > e) e = $3; next }
       { print c, s, e; c=$1; s=$2; e=$3 } END { if (NR) print c, s, e }' > "${B}/targets/targets.bed"
[ -s "${B}/targets/targets.bed" ] || { echo "ERROR: no Ensembl exon overlaps the demo targets (${ENSEMBL_GTF})" >&2; exit 1; }
[ "$(cat "${TMP}/targets_missed.txt")" -eq 0 ] || echo "  NOTE: $(cat "${TMP}/targets_missed.txt") demo target(s) overlap no Ensembl exon; their sites are outside the test targets"
awk -v p="$EXON_PAD" 'BEGIN{OFS="\t"} {s=$2-p; if (s<0) s=0; print $1, s, $3+p}' "${B}/targets/targets.bed" \
| awk 'BEGIN{OFS="\t"} NR==1 {c=$1; s=$2; e=$3; next}
       $2 <= e { if ($3 > e) e = $3; next }
       { print c, s, e; c=$1; s=$2; e=$3 } END { print c, s, e }' > "${B}/targets/targets_pad${EXON_PAD}.bed"
sx "$SIF_ALIGN" bgzip -c "${B}/targets/targets_pad${EXON_PAD}.bed" > "${B}/targets/targets_pad${EXON_PAD}.bed.gz"
sx "$SIF_ALIGN" tabix -f -p bed "${B}/targets/targets_pad${EXON_PAD}.bed.gz"
sx "$SIF_GATK" gatk BedToIntervalList -I "${B}/targets/targets.bed" \
    -SD "${B}/reference/${CHROM}.dict" -O "${B}/targets/targets.interval_list"
sx "$SIF_GATK" gatk BedToIntervalList -I "${B}/targets/targets_pad${EXON_PAD}.bed" \
    -SD "${B}/reference/${CHROM}.dict" -O "${B}/targets/targets_pad${EXON_PAD}.interval_list"
sx "$SIF_GATK" gatk SplitIntervals -R "${B}/reference/${CHROM}.fa" \
    -L "${B}/targets/targets_pad${EXON_PAD}.interval_list" \
    --scatter-count "$SCATTER_N" -O "${B}/targets/scatter"
echo "  $(wc -l < "${B}/targets/targets.bed") target intervals, $(awk '{s+=$3-$2} END{print s}' "${B}/targets/targets.bed") bp"

## gene BED for the chromosome (gene LOH, MSI gene map): chr, start, end, symbol, Ensembl ID
## (same layout as README Appendix A, step 6.2; genes without a name keep their ID as symbol)
zcat -f "$ENSEMBL_GTF" \
| awk -F'\t' -v n="$NUM" -v c="$CHROM" 'BEGIN{OFS="\t"}
    $1 == n && $3 == "gene" && match($9, /gene_id "[^"]+"/) {
        id = substr($9, RSTART + 9, RLENGTH - 10); sym = id
        if (match($9, /gene_name "[^"]+"/)) sym = substr($9, RSTART + 11, RLENGTH - 12)
        print c, $4 - 1, $5, sym, id }' \
| LC_ALL=C sort -k1,1 -k2,2n > "${B}/targets/genes.bed"

## ---- 4. VEP cache: this chromosome only -------------------------------------
echo "== VEP cache"
VSRC="${VEP_CACHE_DIR}/homo_sapiens/${VEP_CACHE_VERSION}_GRCh38"
VDST="${B}/vep_cache/homo_sapiens/${VEP_CACHE_VERSION}_GRCh38"
mkdir -p "$VDST"
find "$VSRC" -maxdepth 1 -type f -exec cp {} "$VDST/" \;          # info.txt, chr_synonyms.txt, ...
if   [ -d "${VSRC}/${NUM}" ];   then VC=$NUM
elif [ -d "${VSRC}/${CHROM}" ]; then VC=$CHROM
else echo "ERROR: no ${NUM}/ or ${CHROM}/ folder in ${VSRC}" >&2; exit 1; fi
mkdir -p "${VDST}/${VC}"
## transcript / regulation chunks (<start>-<end>[_reg].gz) that overlap a window
for f in "${VSRC}/${VC}"/*-*.gz; do
    [ -e "$f" ] || continue
    r=$(basename "$f" .gz); r=${r%%_*}; cs=${r%-*}; ce=${r#*-}
    awk -v cs="$cs" -v ce="$ce" '$2 < ce + 0 && $3 >= cs - 1 { f = 1 } END { exit !f }' "$WINDOWS" && cp "$f" "${VDST}/${VC}/"
done
## known variants (indexed cache): only the windows; the window names use the cache's chromosome name.
## The cut file is indexed like the original: index type and sequence / start / end columns read
## from its .csi or .tbi header (no assumption about the cache's column layout).
AV="${VSRC}/${VC}/all_vars.gz"
if [ -s "$AV" ]; then
    if   [ -e "${AV}.csi" ]; then IX=csi; read -r CS CB CE < <(gzip -dc "${AV}.csi" | od -An -t d4 -j 20 -N 12)
    elif [ -e "${AV}.tbi" ]; then IX=tbi; read -r CS CB CE < <(gzip -dc "${AV}.tbi" | od -An -t d4 -j 12 -N 12)
    else echo "ERROR: ${AV} has no .csi / .tbi index" >&2; exit 1; fi
    awk -v c="$VC" 'BEGIN { OFS = "\t" } { print c, $2 + 1, $3 }' "$WINDOWS" > "${TMP}/vep_regions.txt"
    ## windows are sorted and merged, so tabix -R output stays sorted; a record spanning two windows is printed twice
    sx "$SIF_ALIGN" tabix -R "${TMP}/vep_regions.txt" "$AV" | awk '!seen[$0]++' \
        | sx "$SIF_ALIGN" bgzip -c > "${VDST}/${VC}/all_vars.gz"
    if [ "$IX" = csi ]; then sx "$SIF_ALIGN" tabix -C -s "$CS" -b "$CB" -e "$CE" "${VDST}/${VC}/all_vars.gz"
    else sx "$SIF_ALIGN" tabix -s "$CS" -b "$CB" -e "$CE" "${VDST}/${VC}/all_vars.gz"; fi
    ## the cut file must answer a query exactly like the original
    q=$(awk -v c="$VC" 'NR == 1 { print c ":" $2 + 1 "-" $3; exit }' "$WINDOWS")
    [ "$(sx "$SIF_ALIGN" tabix "$AV" "$q" | md5sum)" = "$(sx "$SIF_ALIGN" tabix "${VDST}/${VC}/all_vars.gz" "$q" | md5sum)" ] \
        || { echo "ERROR: cut VEP all_vars.gz does not answer like the original for $q" >&2; exit 1; }
fi
echo "  $(du -sh "${B}/vep_cache" | cut -f1)"

## ---- 5. MSI site list -------------------------------------------------------
echo "== MSI sites"
sx "$SIF_MSI" msisensor-pro scan -d "${B}/reference/${CHROM}.fa" -o "${TMP}/msi_all.list"
## header + sites inside the windows (few windows: a plain scan is fast)
awk -F'\t' 'NR == FNR { n++; ws[n] = $2; we[n] = $3; next }
    FNR == 1 { print; next }
    { for (i = 1; i <= n; i++) if ($2 > ws[i] && $2 <= we[i]) { print; break } }' "$WINDOWS" "${TMP}/msi_all.list" > "${B}/msi/${CHROM}.msisensor.list"
echo "  $(( $(wc -l < "${B}/msi/${CHROM}.msisensor.list") - 1 )) microsatellites in the windows"

## ---- 6. mini CTAT library from the reference-fusion partner genes -----------
echo "== mini CTAT library"
CTAT_GTF="${CTAT_LIB}/ref_annot.gtf"
CTAT_FA="${CTAT_LIB}/ref_genome.fa"
grep -v '^#' "$REF_FUSIONS" | awk -F'\t' 'NF>=2 {print $1; print $2}' | LC_ALL=C sort -u > "${TMP}/genes.txt"

## partner-gene spans +/- flank, merged per chromosome -> mini contigs. The span is taken over all
## records of the gene: the CTAT GTF adds CUSTOM transcripts that can reach beyond the gene line.
awk -F'\t' -v F="$RNA_FLANK_BP" '
    NR == FNR { g[$1] = 1; next }
    /^#/ { next }
    match($9, /gene_name "[^"]+"/) {
        n = substr($9, RSTART + 11, RLENGTH - 12)
        if (n in g) { k = $1 SUBSEP n; if (!(k in lo) || $4 < lo[k]) lo[k] = $4; if ($5 > hi[k]) hi[k] = $5 }
    }
    END { for (k in lo) { split(k, a, SUBSEP); s = lo[k] - F; if (s < 1) s = 1; print a[1] "\t" s "\t" hi[k] + F } }' "${TMP}/genes.txt" "$CTAT_GTF" \
| LC_ALL=C sort -k1,1 -k2,2n \
| awk 'BEGIN{OFS="\t"} NR==1 {c=$1; s=$2; e=$3; next}
       $1 == c && $2 <= e { if ($3 > e) e = $3; next }
       { print c, s, e; c=$1; s=$2; e=$3 } END { print c, s, e }' > "${TMP}/mini_regions.tsv"     # 1-based closed

## FASTA: one contig per chromosome, named as the chromosome (Arriba searches only 1-22, X, Y by default);
## the regions of a chromosome in genomic order, RNA_GAP_BP Ns between them
for C in $(cut -f1 "${TMP}/mini_regions.tsv" | uniq); do
    echo ">${C}"
    n=0
    while IFS=$'\t' read -r _ S E; do
        [ "$n" -eq 0 ] || head -c "$RNA_GAP_BP" /dev/zero | tr '\0' N
        sx "$SIF_ALIGN" samtools faidx "$CTAT_FA" "${C}:${S}-${E}" | grep -v '^>' | tr -d '\n'
        n=$((n + 1))
    done < <(awk -F'\t' -v c="$C" '$1 == c' "${TMP}/mini_regions.tsv")
    echo
done | fold -w 60 > "${TMP}/mini_genome.fa"

## GTF: keep genes whose records (CUSTOM transcripts included) all lie inside one region, shift
## coordinates to the region's place on the contig. Two passes over the GTF: extent per gene, then output.
awk -F'\t' -v G="$RNA_GAP_BP" 'BEGIN{OFS="\t"}
    FNR == 1 { f++ }
    f == 1 { n++; rc[n]=$1; rs[n]=$2; re[n]=$3; if ($1 != pc) { pc = $1; o = 0 }; ro[n] = o; o += $3 - $2 + 1 + G; next }
    /^#/ { next }
    { match($9, /gene_id "[^"]+"/); gid = substr($9, RSTART, RLENGTH) }
    f == 2 {
        if (!(gid in gc)) { gc[gid] = $1; lo[gid] = $4; hi[gid] = $5 }
        else { if ($1 != gc[gid]) gc[gid] = "\001"; if ($4 < lo[gid]) lo[gid] = $4; if ($5 > hi[gid]) hi[gid] = $5 }
        next
    }
    {
        if (!(gid in keep)) {
            keep[gid] = 0
            for (i = 1; i <= n; i++)
                if (gc[gid] == rc[i] && lo[gid] >= rs[i] && hi[gid] <= re[i]) { keep[gid] = i; break }
        }
        if (keep[gid]) {
            i = keep[gid]
            $4 = $4 - rs[i] + 1 + ro[i]; $5 = $5 - rs[i] + 1 + ro[i]
            print
        }
    }' "${TMP}/mini_regions.tsv" "$CTAT_GTF" "$CTAT_GTF" > "${TMP}/mini_annot.gtf"
N_GENES=$(awk -F'\t' '$3 == "gene"' "${TMP}/mini_annot.gtf" | wc -l)
[ "$N_GENES" -gt 0 ] || { echo "ERROR: no genes kept for the mini CTAT GTF (does ${CTAT_GTF} have 'gene' lines?)" >&2; exit 1; }
## every GTF record must lie on its contig (Arriba and STAR-Fusion read the sequence at these coordinates)
bad=$(awk -F'\t' 'FNR == NR { if (/^>/) c = substr($1, 2); else len[c] += length($0); next }
    !($1 in len) || $4 < 1 || $5 > len[$1]' "${TMP}/mini_genome.fa" "${TMP}/mini_annot.gtf" | head -3)
[ -z "$bad" ] || { echo "ERROR: mini CTAT GTF records outside their contig:" >&2; echo "$bad" >&2; exit 1; }

FA_ARGS=""
if [ -n "$CTAT_FUSION_ANNOT_LIB" ] && [ -s "$CTAT_FUSION_ANNOT_LIB" ]; then
    ## only the entries of the mini library's genes (the full library is large)
    zcat -f "$CTAT_FUSION_ANNOT_LIB" | awk -F'\t' 'NR == FNR { g[$1] = 1; next }
        { split($1, p, "--"); if ((p[1] in g) || (p[2] in g)) print }' "${TMP}/genes.txt" - | gzip -c > "${TMP}/fusion_annot_lib.dat.gz"
    FA_ARGS="$FA_ARGS --fusion_annot_lib ${TMP}/fusion_annot_lib.dat.gz"
fi
[ -n "$CTAT_ANNOT_FILTER_RULE" ] && [ -s "$CTAT_ANNOT_FILTER_RULE" ] && FA_ARGS="$FA_ARGS --annot_filter_rule $CTAT_ANNOT_FILTER_RULE"
CB="${B}/ctat_mini/ctat_genome_lib_build_dir"
CTAT_WORK="${TMP}/ctat_build"     # prep_genome_lib.pl writes its intermediate files to the folder it runs in
mkdir -p "$CB" "${CTAT_WORK}/__dfam_ref_annot.cdsplus.fa"
for f in ref_annot.cdsplus.fa PFAM.domtblout.dat.gz; do
    [ -s "${CTAT_LIB}/${f}" ] || { echo "ERROR: ${CTAT_LIB}/${f} not found (part of the CTAT plug-n-play library)" >&2; exit 1; }
done
awk -F'\t' '$3 == "transcript" && match($9, /transcript_id "[^"]+"/) { print substr($9, RSTART + 15, RLENGTH - 16) }' \
    "${TMP}/mini_annot.gtf" | LC_ALL=C sort -u > "${TMP}/mini_transcripts.txt"

## Dfam: the full library's ref_annot.cdsplus.fa is already repeat-masked (lower case). Its masked
## stretches of the mini transcripts are written as dfamscan output, and the dfamscan step is marked
## done, so prep_genome_lib.pl masks the mini transcripts the same way without the Dfam database.
awk 'NR == FNR { t[$1] = 1; next }
    function flush(   rest, off) {
        if (acc in t) {
            rest = seq; off = 0
            while (match(rest, /[a-z]+/)) {
                print "dfam - " acc " 0 0 0 0 0 + 0 0 " off + RSTART " " off + RSTART + RLENGTH - 1
                off += RSTART + RLENGTH - 1; rest = substr(rest, RSTART + RLENGTH)
            }
        }
        acc = ""; seq = ""
    }
    /^>/ { flush(); acc = substr($1, 2); next }
    acc in t { seq = seq $0 }
    END { flush() }' "${TMP}/mini_transcripts.txt" "${CTAT_LIB}/ref_annot.cdsplus.fa" \
    > "${CTAT_WORK}/__dfam_ref_annot.cdsplus.fa/dfam.out"
touch "${CTAT_WORK}/__dfam_ref_annot.cdsplus.fa/dfamscan.ok"

## Pfam: the full library's domain hits of the mini transcripts, indexed in the mini library
zcat "${CTAT_LIB}/PFAM.domtblout.dat.gz" | awk 'NR == FNR { t[$1] = 1; next }
    /^#/ { next }
    { n = split($4, q, "|"); for (i = 1; i <= n; i++) if (q[i] in t) { print; next } }' \
    "${TMP}/mini_transcripts.txt" - | gzip -c > "${CB}/PFAM.domtblout.dat.gz"
sx "$SIF_STARFUSION" "${PREP_GENOME_LIB%/*}/util/index_pfam_domain_info.pl" \
    --pfam_domains "${CB}/PFAM.domtblout.dat.gz" --genome_lib_dir "$CB"

# shellcheck disable=SC2086
( cd "$CTAT_WORK" && sx "$SIF_STARFUSION" "$PREP_GENOME_LIB" \
    --genome_fa "${TMP}/mini_genome.fa" \
    --gtf "${TMP}/mini_annot.gtf" \
    $FA_ARGS \
    --dfam_db "${CTAT_WORK}/__dfam_ref_annot.cdsplus.fa/dfam.out" \
    --CPU "$CPUS" \
    --output_dir "$CB" )
echo "  $(wc -l < "${TMP}/mini_regions.tsv") regions on $(grep -c "^>" "${TMP}/mini_genome.fa") contigs, $(grep -c $'\tgene\t' "${TMP}/mini_annot.gtf") genes, $(wc -l < "${CTAT_WORK}/__dfam_ref_annot.cdsplus.fa/dfam.out") masked repeats, $(zcat "${CB}/PFAM.domtblout.dat.gz" | wc -l) Pfam hits"
## not shipped: the STAR index (setup.sh --test rebuilds it) and the checkpoints of the library build
rm -rf "${CB}/ref_genome.fa.star.idx" "${CB}"/__* "${CB}"/*.ok
## BLAST database of the genome made again from inside the folder: its title is then
## "ref_genome.fa" instead of the full local path
( cd "$CB" && rm -f ref_genome.fa.n?? && sx "$SIF_STARFUSION" makeblastdb -in ref_genome.fa -dbtype nucl >/dev/null )

## ---- 7. demo reads + samplesheets -------------------------------------------
echo "== demo reads"
cp "${DEMO_DIR}"/fastq/*.fastq.gz "${B}/fastq/"
cp "${DEMO_DIR}"/samplesheets/*.csv "${B}/samplesheets/"
cp "${DEMO_DIR}/demo_selection.tsv" "${DEMO_DIR}/demo_sizes.tsv" "${B}/"

## ---- 8. params templates (setup.sh replaces @BUNDLE@ @CONTAINERS@ @PIPELINE@ @RUN@) ----
echo "== params templates"
PAD=$EXON_PAD
cat > "${B}/params_templates/params_test_common.yaml" <<EOF
pipeline_root   : @PIPELINE@                 # repository root (genomics_pipeline/)
container_dir   : @CONTAINERS@
bind_paths      : ['@BUNDLE@', '@RUN@']
fastq_root      : @BUNDLE@/fastq
dedup_mode         : markdup
umi_read_structure : null
bqsr               : false
EOF
cat > "${B}/params_templates/params_test_dna_refs.yaml" <<EOF
assay                : wes
ref_index_dir        : @BUNDLE@/reference/bwa_mem2
ref_fasta            : @BUNDLE@/reference/${CHROM}.fa
ref_fai              : @BUNDLE@/reference/${CHROM}.fa.fai
ref_dict             : @BUNDLE@/reference/${CHROM}.dict
interval_bed         : @BUNDLE@/targets/targets.bed
bait_interval_list   : @BUNDLE@/targets/targets_pad${PAD}.interval_list
target_interval_list : @BUNDLE@/targets/targets.interval_list
call_regions_gz      : @BUNDLE@/targets/targets_pad${PAD}.bed.gz
scatter_intervals    : @BUNDLE@/targets/scatter
gene_bed             : @BUNDLE@/targets/genes.bed
dbsnp                : @BUNDLE@/resources/dbsnp.vcf.gz
mills                : @BUNDLE@/resources/mills.vcf.gz
known_indels         : @BUNDLE@/resources/known_indels.vcf.gz
somalier_sites       : @BUNDLE@/resources/somalier_sites.vcf.gz
vep_cache_dir        : @BUNDLE@/vep_cache
vep_cache_version    : ${VEP_CACHE_VERSION}
clinvar_vcf          : @BUNDLE@/resources/clinvar.vcf.gz
annotsv_dir          : null      # AnnotSV annotations not bundled: SV/CNV annotation skipped
cosmic_vcf           : null      # COSMIC is licensed: not bundled
cosmic_cgc_tsv       : null
EOF
{
    cat "${B}/params_templates/params_test_common.yaml" "${B}/params_templates/params_test_dna_refs.yaml"
    cat <<EOF
work_root       : @RUN@/test_somatic
outdir          : @RUN@/test_somatic/Result
dna_samplesheet : @BUNDLE@/samplesheets/dna_somatic.csv
analysis        : somatic
start_at        : mapping
stop_at         : classification
germline_resource : @BUNDLE@/resources/germline_resource.vcf.gz
panel_of_normals  : @BUNDLE@/resources/panel_of_normals.vcf.gz
pileup_variants   : @BUNDLE@/resources/pileup_variants.vcf.gz
msisensor_list    : @BUNDLE@/msi/${CHROM}.msisensor.list
cnvkit_pon         : null    # one chromosome: CNV / purity / TMB / signatures are not meaningful
sequenza_gc_wiggle : null
compute_tmb        : false
mutational_signatures : false
EOF
} > "${B}/params_templates/params_test_somatic.yaml"
{
    cat "${B}/params_templates/params_test_common.yaml" "${B}/params_templates/params_test_dna_refs.yaml"
    cat <<EOF
work_root       : @RUN@/test_germline
outdir          : @RUN@/test_germline/Result
dna_samplesheet : @BUNDLE@/samplesheets/dna_germline.csv
analysis        : germline
start_at        : mapping
stop_at         : classification
germline_caller : haplotypecaller
germline_filter : nv
run_gcnv        : false
hapmap          : @BUNDLE@/resources/hapmap.vcf.gz
omni            : @BUNDLE@/resources/omni.vcf.gz
thousandg_snps  : @BUNDLE@/resources/thousandg_snps.vcf.gz
EOF
} > "${B}/params_templates/params_test_germline.yaml"
{
    cat "${B}/params_templates/params_test_common.yaml"
    cat <<EOF
work_root       : @RUN@/test_rna
outdir          : @RUN@/test_rna/Result
rna_samplesheet : @BUNDLE@/samplesheets/rna_fusion.csv
assay           : rna
analysis        : rna_fusion
start_at        : mapping
stop_at         : classification
ctat_lib        : @BUNDLE@/ctat_mini/ctat_genome_lib_build_dir
ref_fasta       : @BUNDLE@/ctat_mini/ctat_genome_lib_build_dir/ref_genome.fa
ref_fai         : @BUNDLE@/ctat_mini/ctat_genome_lib_build_dir/ref_genome.fa.fai
gtf             : @BUNDLE@/ctat_mini/ctat_genome_lib_build_dir/ref_annot.gtf
star_index      : null
use_arriba          : true     # runs without blacklist: its GRCh38 coordinates do not fit the mini genome
use_starfusion      : true
use_fusioncatcher   : false    # FusionCatcher DB (~19 GB) not bundled
use_fusioninspector : true
arriba_blacklist       : null
arriba_known_fusions   : null
arriba_protein_domains : null
fusioncatcher_db       : null
known_fusions_tsv      : null
fusion_min_callers     : 2
EOF
} > "${B}/params_templates/params_test_rna.yaml"
rm -f "${B}/params_templates/params_test_common.yaml" "${B}/params_templates/params_test_dna_refs.yaml"

## ---- 9. manifest + tarball for Zenodo ---------------------------------------
echo "== package"
## reference shipped gzipped (setup.sh --test unpacks it and builds the bwa-mem2 index)
gzip -9 -f "${B}/reference/${CHROM}.fa"
## size limits: no file over MAX_FILE_MB
big=$(find "$B" -type f -size +"${MAX_FILE_MB}"M -printf '%s\t%p\n' | sort -rn)
[ -z "$big" ] || { echo "ERROR: files over ${MAX_FILE_MB} MB (GitHub limit 100 MB):" >&2; echo "$big" >&2; exit 1; }
echo "  largest files:"; find "$B" -type f -printf '%s\t%P\n' | sort -rn | awk -F'\t' 'NR <= 8 { printf "    %8.1f MB  %s\n", $1 / 1048576, $2 }'
rm -rf "$TMP"
## the bundle is public: no file may contain a local path or the user name (PRIV)
leak=$(find "$B" -type f | while read -r f; do zcat -f "$f" 2>/dev/null | grep -a -q -F "$PRIV" && echo "  ${f#"$B"/}"; done || true)
[ -z "$leak" ] || { echo "ERROR: local paths or user name found in:" >&2; echo "$leak" >&2; exit 1; }
( cd "$B" && find . -type f ! -name MANIFEST.md5 -print0 | LC_ALL=C sort -z | xargs -0 md5sum > MANIFEST.md5 )
printf 'bundle_version\t%s\nchromosome\t%s\nbuilt\t%s\n' "$BUNDLE_VERSION" "$CHROM" "$(date +%F)" > "${B}/BUNDLE_INFO.tsv"
TARBALL="$(dirname "$B")/$(basename "$B").tar.gz"
tar -C "$(dirname "$B")" -czf "$TARBALL" "$(basename "$B")"
md5sum "$TARBALL" | tee "${TARBALL}.md5"
echo "Test it: bash setup.sh --test <dir> --bundle ${TARBALL}"
echo "Then upload it to Zenodo and put its URL and MD5 into setup.sh (TEST_BUNDLE_URL, TEST_BUNDLE_MD5)."
du -sh "$TARBALL"
MB=$(( $(stat -c %s "$TARBALL") / 1048576 ))
[ "$MB" -le "$MAX_BUNDLE_MB" ] || { echo "ERROR: bundle is ${MB} MB (limit ${MAX_BUNDLE_MB}); lower N_MSI / MAX_RNA_PAIRS or MIN_SNV in make_demo_subset.sh" >&2; exit 1; }
