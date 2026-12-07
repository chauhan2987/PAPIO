#!/usr/bin/env bash
#------------------------------------------------------------------------------
# Author : Pankaj Chauhan
# Purpose: Deep check of every reference resource named in one or more PAPIO
#          params YAMLs: files complete (not truncated or corrupt), indexes
#          current, contig names and lengths matching the genome, BED and
#          interval lists in reference order and within contig bounds,
#          genome-wide resources covering every primary chromosome, and
#          index folders (bwa-mem2, STAR, VEP, ...) complete.
#          Nothing is modified. A TSV report is written next to the run.
#
# Usage  : bash verify_references.sh [--quick] [--threads N] <params.yaml> [params.yaml ...]
#          finds nextflow/ from its own location, the current folder or the params file (or set PAPIO_NF=<nextflow dir>)
#          --quick     headers, sizes, EOF markers and indexes only (minutes);
#                      the default also decompresses and parses every file (can take
#                      an hour or more with gnomAD and the VEP cache)
#          --threads N decompression threads (default 4)
#          Tools: bcftools, bgzip, tabix and samtools are taken from PATH, otherwise from
#          the align container (container_dir/container_align) through singularity/apptainer.
# Exit   : 0 = no FAIL (WARNs allowed), 1 = at least one FAIL
#------------------------------------------------------------------------------
set -uo pipefail

###### GLOBAL VARIABLES
QUICK=0; THREADS=4; PARAMS_FILES=()
while [ $# -gt 0 ]; do
    case $1 in
        --quick)   QUICK=1 ;;
        --threads) THREADS=${2:?--threads needs a number}; shift ;;
        -h|--help) sed -n '3,20p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *)         PARAMS_FILES+=("$1") ;;
    esac
    shift
done
[ "${#PARAMS_FILES[@]}" -gt 0 ] || { sed -n '3,20p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
## Function to find the pipeline's nextflow/ folder (= ${projectDir}): PAPIO_NF, else the first folder holding
## nextflow/main.nf found upward from this script, the current folder or the first params file
find_nf() {
    local d
    [ -n "${PAPIO_NF:-}" ] && { (cd "$PAPIO_NF" 2>/dev/null && pwd -P) || echo "$PAPIO_NF"; return; }
    for d in "$(cd "$(dirname "$0")" 2>/dev/null && pwd -P)" "$PWD" "$(cd "$(dirname "${PARAMS_FILES[0]}")" 2>/dev/null && pwd -P)"; do
        while [ -n "$d" ] && [ "$d" != / ]; do
            [ -s "$d/nextflow/main.nf" ] && { echo "$d/nextflow"; return; }
            [ "$(basename "$d")" = nextflow ] && [ -s "$d/main.nf" ] && { echo "$d"; return; }
            d=$(dirname "$d")
        done
    done
}
PROJECT_DIR=$(find_nf)
[ -n "$PROJECT_DIR" ] && [ -s "$PROJECT_DIR/main.nf" ] || { echo "ERROR: cannot find the pipeline's nextflow/ folder (\${projectDir} in the params); set PAPIO_NF=<path>/nextflow" >&2; exit 1; }
NF_CONFIG=${PROJECT_DIR}/nextflow.config
REPORT=reference_check_$(date +%Y%m%d_%H%M%S).tsv
BGZF_EOF=1f8b08040000000000ff0600424302001b0003000000000000000000
GRCH38_CHR1=248956422
N_PASS=0; N_WARN=0; N_FAIL=0
TMP=$(mktemp -d "${TMPDIR:-/tmp}/papio_refcheck.XXXXXX"); trap 'rm -rf "$TMP"' EXIT

## params keys by kind (a key absent from every params file is skipped)
VCF_KEYS="dbsnp mills known_indels germline_resource panel_of_normals pileup_variants hapmap omni thousandg_snps
somalier_sites clinvar_vcf cosmic_vcf gnomad_faf_vcf"
AF_KEYS="germline_resource pileup_variants"          # GATK reads INFO/AF from these
BED_KEYS="interval_bed call_regions_gz gene_bed tmb_coding_bed arm_bed coverage_report_bed"
ILIST_KEYS="bait_interval_list target_interval_list preprocessed_intervals"
SCATTER_KEYS="scatter_intervals germline_scatter_intervals gcnv_scatter_intervals"
GTF_KEYS="gtf telescope_gtf"
GZ_KEYS="arriba_blacklist arriba_known_fusions cosmic_cgc_tsv roh_af_file"
TEXT_KEYS="arriba_protein_domains known_fusions_tsv germline_report_genes somalier_ancestry_labels contig_ploidy_priors gcnv_annotated_intervals"

#------------------------------------------------------------------------------
##### Functions

## Functions to report (screen + TSV)
pass()    { echo "  PASS  $1: $2"; printf 'PASS\t%s\t%s\n' "$1" "$2" >> "$REPORT"; N_PASS=$((N_PASS + 1)); }
warn()    { echo "  WARN  $1: $2"; printf 'WARN\t%s\t%s\n' "$1" "$2" >> "$REPORT"; N_WARN=$((N_WARN + 1)); }
fail()    { echo "  FAIL  $1: $2"; printf 'FAIL\t%s\t%s\n' "$1" "$2" >> "$REPORT"; N_FAIL=$((N_FAIL + 1)); }
section() { echo; echo "== $*"; }

## Function to read a top-level scalar from a params YAML (empty if absent/null)
yget() {
    local v
    v=$(awk -v k="$2" '
        $0 ~ "^"k"[[:space:]]*:" {
            sub(/\r$/, ""); sub(/^[^:]*:[[:space:]]*/, ""); sub(/[[:space:]]+#.*$/, ""); sub(/[[:space:]]+$/, "")
            gsub(/^["\047]|["\047]$/, ""); print; exit }' "$1")
    [ "$v" = "null" ] || [ "$v" = "~" ] && v=""
    v=${v//\$\{projectDir\}/$PROJECT_DIR}; v=${v//\$\{baseDir\}/$PROJECT_DIR}; v=${v//\$\{launchDir\}/$PWD}
    echo "$v"
}

## Function to read a key from the first params file that sets it (no expansion)
pget1() { local f v; for f in "${PARAMS_FILES[@]}"; do v=$(yget "$f" "$1"); [ -n "$v" ] && { echo "$v"; return; }; done; }

## Function to read a key and expand ${key} / ${params.key} written in its value (e.g. ${pipeline_root}/references)
pget() {
    local v i=0 k
    v=$(pget1 "$1")
    while [[ $v =~ \$\{(params\.)?([A-Za-z_][A-Za-z0-9_]*)\} ]] && [ "$i" -lt 10 ]; do
        k=${BASH_REMATCH[2]}; v=${v//"${BASH_REMATCH[0]}"/$(pget1 "$k")}; i=$((i + 1))
    done
    echo "$v"
}

## Function: msisensor-pro version (e.g. 1.2.0) of the pipeline's msisensor container, else from PATH; empty if neither runs
msi_version() {
    local cd cn sif rt
    cd=$(pget container_dir); cn=$(pget container_msisensor)
    [ -z "$cn" ] && cn=$(grep -E '^[[:space:]]*container_msisensor[[:space:]]*=' "$NF_CONFIG" 2>/dev/null | head -1 | sed -E "s/.*=[[:space:]]*'([^']+)'.*/\1/")
    sif="${cd}/${cn}"; rt=$(command -v singularity || command -v apptainer)
    if [ -n "$cn" ] && [ -s "$sif" ] && [ -n "$rt" ]; then "$rt" exec "$sif" msisensor-pro 2>&1 | grep -m1 -oE '[0-9]+\.[0-9]+\.[0-9]+'; return; fi
    command -v msisensor-pro >/dev/null 2>&1 && msisensor-pro 2>&1 | grep -m1 -oE '[0-9]+\.[0-9]+\.[0-9]+'
}

## Function to run an htslib tool natively or in the align container
tool() { if [ -n "$SIF" ]; then "$RUNTIME" exec $BIND "$SIF" "$@"; else "$@"; fi; }

## Function: human-readable size
hsize() { numfmt --to=iec --suffix=B "$(stat -L -c %s "$1")" 2>/dev/null || stat -L -c %s "$1"; }

## Function: file exists and is not empty (reports FAIL otherwise)
present() {
    if [ ! -e "$2" ]; then fail "$1" "missing: $2"; return 1; fi
    if [ ! -s "$2" ]; then fail "$1" "empty file: $2"; return 1; fi
    [ -r "$2" ] || { fail "$1" "not readable: $2"; return 1; }
}

## Function: gzip type of a file -> bgzf | gzip | plain
gztype() {
    local m; m=$(head -c 14 "$1" | od -An -tx1 | tr -d ' \n')
    if [ "${m:0:8}" = "1f8b0804" ] && [ "${m:24:4}" = "4243" ]; then echo bgzf     # FEXTRA with the 'BC' subfield
    elif [ "${m:0:4}" = "1f8b" ]; then echo gzip
    else echo plain; fi
}

## Function: compressed-file integrity -> 0 ok; reports FAIL itself. chk_gz <key> <file> [need_bgzf]
chk_gz() {
    local key=$1 f=$2 need=${3:-0} t; t=$(gztype "$f")
    if [ "$t" = plain ]; then [ "$need" = 1 ] && { fail "$key" "not compressed; bgzip it and index it"; return 1; }; return 0; fi
    if [ "$t" = gzip ]; then
        [ "$need" = 1 ] && { fail "$key" "plain gzip, not bgzip: cannot be indexed (zcat | bgzip, then index)"; return 1; }
        if [ "$QUICK" = 0 ] && ! gzip -t "$f" 2>"$TMP/gz.err"; then fail "$key" "corrupt gzip: $(head -1 "$TMP/gz.err")"; return 1; fi
        return 0
    fi
    if [ "$(tail -c 28 "$f" | od -An -tx1 | tr -d ' \n')" != "$BGZF_EOF" ]; then
        fail "$key" "no BGZF end-of-file block: file TRUNCATED (incomplete download or copy) - re-copy it"; return 1
    fi
    if [ "$QUICK" = 0 ] && ! tool bgzip -t "$f" 2>"$TMP/gz.err"; then fail "$key" "corrupt bgzip block: $(grep -m1 . "$TMP/gz.err")"; return 1; fi
    return 0
}

## Function: tabix/csi index present. chk_index <key> <file>
chk_index() {
    local key=$1 f=$2 i=""
    [ -s "${f}.tbi" ] && i="${f}.tbi"; [ -z "$i" ] && [ -s "${f}.csi" ] && i="${f}.csi"
    [ -z "$i" ] && { fail "$key" "no .tbi/.csi index (tabix -p vcf|bed $f)"; return 1; }
    return 0                                         # a stale index is caught by the record count (full mode)
}

## Function: awk that reads the .fai first (contig -> rank, length) - used by the order/bounds checks
## prints a one-line summary "n=.. bad_contig=.. out_of_bounds=.. bad_interval=.. unordered=.. overlaps=.. bp=.. missing=.."
## argument: 1 = BED (0-based, half-open), 0 = interval_list (1-based, closed); stdin: chrom<TAB>start<TAB>end
scan_intervals() {
    awk -F'\t' -v bed="$1" '
        NR == FNR { rank[$1] = FNR; len[$1] = $2; if ($1 ~ /^(chr)?([0-9]+|X)$/) prim[$1] = 1; next }
        {
            c = $1; s = $2 + 0; e = $3 + 0; n++
            if (!(c in rank)) { badc++; if (!(c in bc)) { bc[c] = 1; if (nb++ < 3) bl = bl (bl ? "," : "") c } ; next }
            seen[c] = 1
            if (e > len[c]) oob++
            if ((bed && s >= e) || (!bed && s > e) || s < 0) badi++
            r = rank[c]
            if (r < pr || (r == pr && s < ps)) unord++
            else if (r == pr && (bed ? s < pe : s <= pe)) ovl++
            if (r != pr || e > pe) pe = e
            pr = r; ps = s; bp += e - s + (bed ? 0 : 1)
        }
        END {
            for (c in prim) if (!(c in seen)) { miss = miss (miss ? "," : "") c }
            printf "n=%d bad_contig=%d bad_contig_names=%s out_of_bounds=%d bad_interval=%d unordered=%d overlaps=%d bp=%d missing=%s\n",
                n, badc, (bl ? bl : "-"), oob, badi, unord, ovl, bp, (miss ? miss : "-") }' "$FAI" -
}

## Function: field from a scan_intervals summary line
sv() { echo "$1" | tr ' ' '\n' | awk -F= -v k="$2" '$1 == k { print $2 }'; }

## Function: missing primary contigs worth a FAIL (autosomes) vs WARN (X only); prints the list
autosomes_missing() { echo "$1" | tr ',' '\n' | grep -vE '^(chr)?X$|^-$' | paste -sd, -; }

## Function to judge a scan summary. judge <key> <summary> <genome_wide 0|1> <order_level FAIL|WARN> <what>
judge() {
    local key=$1 s=$2 gw=$3 lvl=$4 what=$5 ok=1 m am
    [ "$(sv "$s" n)" -gt 0 ] || { fail "$key" "no records"; return; }
    [ "$(sv "$s" bad_contig)" -gt 0 ] && { fail "$key" "$(sv "$s" bad_contig) records on contigs absent from the reference (e.g. $(sv "$s" bad_contig_names)): wrong build or naming (chr1 vs 1)"; ok=0; }
    [ "$(sv "$s" out_of_bounds)" -gt 0 ] && { fail "$key" "$(sv "$s" out_of_bounds) records past the contig end: different genome build"; ok=0; }
    [ "$(sv "$s" bad_interval)" -gt 0 ] && { fail "$key" "$(sv "$s" bad_interval) intervals with start ≥ end or negative start"; ok=0; }
    if [ "$(sv "$s" unordered)" -gt 0 ]; then
        if [ "$lvl" = FAIL ]; then fail "$key" "not in reference order (e.g. alphabetical chr1, chr10, chr2 ...): re-sort it (all columns kept)"
        else warn "$key" "not in reference order (e.g. alphabetical chr1, chr10, chr2 ...): re-sort it (all columns kept)"; fi
        ok=0
    fi
    if [ "$gw" = 1 ]; then
        m=$(sv "$s" missing); am=$(autosomes_missing "$m")
        if [ -n "$am" ]; then fail "$key" "no records on $am: file incomplete (truncated, or subset to some chromosomes)"; ok=0
        elif [ "$m" != "-" ]; then warn "$key" "no records on $m"; fi
    fi
    [ "$ok" = 1 ] && pass "$key" "$(sv "$s" n) $what$( [ "$what" = records ] || echo ", $(sv "$s" bp | numfmt --to=si 2>/dev/null || sv "$s" bp) bp")$( [ "$(sv "$s" overlaps)" -gt 0 ] && echo ", $(sv "$s" overlaps) overlapping")"
}

## Function: whole VCF check. chk_vcf <key> <file>
chk_vcf() {
    local key=$1 f=$2 first s nidx nrec bad miss
    present "$key" "$f" || return
    chk_gz "$key" "$f" 1 || return
    chk_index "$key" "$f" || return
    if ! tool bcftools view -h "$f" > "$TMP/h" 2>"$TMP/err"; then fail "$key" "header unreadable: $(grep -m1 . "$TMP/err")"; return; fi
    ## header contig lengths must equal the reference (catches hg19/b37 or a different patch level)
    bad=$(awk -F'\t' 'NR == FNR { len[$1] = $2; next }
        /^##contig=/ { id = $0; sub(/.*ID=/, "", id); sub(/[,>].*/, "", id); l = $0
            if (sub(/.*length=/, "", l)) { sub(/[,>].*/, "", l); if ((id in len) && len[id] != l) { n++; if (n <= 3) b = b " " id } } }
        END { if (n) print n ":" b }' "$FAI" "$TMP/h")
    [ -n "$bad" ] && fail "$key" "header ##contig lengths differ from the reference for ${bad%%:*} contigs (${bad#*:}): other genome build"
    case " $AF_KEYS " in *" $key "*)
        grep -q '^##INFO=<ID=AF,' "$TMP/h" && pass "$key" "INFO/AF declared (GATK population allele frequency)" \
            || fail "$key" "no INFO/AF in header: Mutect2/GetPileupSummaries need AF" ;;
    esac
    if [ "$QUICK" = 1 ]; then
        first=$(tool bcftools view -H "$f" 2>/dev/null | head -1 | cut -f1)
        if [ -z "$first" ]; then fail "$key" "no records"
        elif ! awk -v c="$first" '$1 == c { f = 1 } END { exit !f }' "$FAI"; then fail "$key" "first record contig '$first' not in the reference (naming)"
        else
            ## chromosomes with records, from the index: a subset or a cut-short file lacks some
            tool bcftools index -s "$f" 2>/dev/null | cut -f1 > "$TMP/ic"
            miss=$(awk -F'\t' 'NR == FNR { s[$1] = 1; next } $1 ~ /^(chr)?([0-9]+)$/ && !($1 in s) { m = m (m ? "," : "") $1 } END { print m }' "$TMP/ic" "$FAI")
            if [ -s "$TMP/ic" ] && [ -n "$miss" ]; then fail "$key" "index has no records on $miss: file incomplete or subset"
            else pass "$key" "complete (EOF block), indexed, $(hsize "$f")$( [ -s "$TMP/ic" ] && echo ", records on $(wc -l < "$TMP/ic") contigs")"; fi
        fi
        return
    fi
    ## full pass: decompress and parse every record; position order, contigs, bounds, coverage of chromosomes
    tool bcftools view --threads "$THREADS" -H "$f" 2>"$TMP/err" | cut -f1,2 > "$TMP/q"
    if [ "${PIPESTATUS[0]}" -ne 0 ] || grep -qE '^\[E::|Failed|truncated|Error' "$TMP/err"; then
        fail "$key" "corrupt or unparsable after record $(wc -l < "$TMP/q"): $(grep -m1 . "$TMP/err")"; return
    fi
    s=$(awk -F'\t' 'BEGIN { OFS = "\t" } { print $1, $2 - 1, $2 }' "$TMP/q" | scan_intervals 1)
    ## VCF records may legitimately overlap: drop the overlap count from the verdict, keep order/contigs/bounds
    s=$(echo "$s" | sed 's/overlaps=[0-9]*/overlaps=0/')
    ## a few records on contigs the reference lacks (ClinVar NT_*, MT; bundle ALT/HLA) are never read by
    ## region queries: WARN. Most records off the reference means another build or naming (1 vs chr1): FAIL.
    bad=$(sv "$s" bad_contig); nrec=$(sv "$s" n)
    if [ "$bad" -gt 0 ] && [ $((bad * 10)) -lt "$nrec" ]; then
        warn "$key" "$bad of $nrec records on contigs not in the reference (e.g. $(sv "$s" bad_contig_names)): not used by the pipeline"
        s=$(echo "$s" | sed 's/bad_contig=[0-9]*/bad_contig=0/')
    fi
    ## order: GATK reads pileup_variants as an -L interval list (intersected with the targets), so it must be in
    ## reference order; somalier profiles are arrays in sites-file order, so its sites must keep somalier's own order
    ## (the 1000 Genomes profiles were extracted with it); every other VCF is read through its index
    if [ "$(sv "$s" unordered)" -gt 0 ]; then
        case $key in
            somalier_sites)  pass "$key" "in somalier's own site order (keep it: the 1000 Genomes profiles use the same order; do not re-sort)" ;;
            pileup_variants) fail "$key" "not in reference order: its -L intersection with the targets would lose chromosomes - re-sort (bcftools reheader --fai, then bcftools sort)" ;;
            *)               warn "$key" "not in reference order (e.g. alphabetical chr1, chr10, chr2 ...): harmless, the pipeline reads it through its index" ;;
        esac
        s=$(echo "$s" | sed 's/unordered=[0-9]*/unordered=0/')
    fi
    judge "$key" "$s" 1 WARN "records"
    ## index record count must equal the file (stale index from an older copy of the file)
    nrec=$(sv "$s" n); nidx=$(tool bcftools index -n "$f" 2>/dev/null || true)
    if [ -n "$nidx" ] && [ "$nidx" != "$nrec" ]; then fail "$key" "index lists $nidx records, file has $nrec: stale index - re-index (tabix -f -p vcf)"; fi
}

## Function: BED (plain or bgzipped). chk_bed <key> <file> <genome_wide 0|1>
chk_bed() {
    local key=$1 f=$2 gw=$3 s nh t
    present "$key" "$f" || return
    t=$(gztype "$f")
    if [ "$t" != plain ]; then chk_gz "$key" "$f" 1 || return; chk_index "$key" "$f"; fi
    nh=$(zcat -f "$f" | grep -cE '^(#|track|browser)' || true)
    [ "$nh" -gt 0 ] && [ "$key" = interval_bed ] && warn "$key" "$nh header/track lines: use the cleaned copy (README Appendix A, step 4.1)"
    s=$(zcat -f "$f" | grep -vE '^(#|track|browser)' | awk -F'\t' 'BEGIN { OFS = "\t" } NF >= 3 { print $1, $2, $3 } NF < 3 && NF > 0 { print "__short__", 0, 0 }' \
        | scan_intervals 1)
    echo "$(sv "$s" bad_contig_names)" | grep -q __short__ && { fail "$key" "lines with fewer than 3 tab-separated columns (space-separated?)"; return; }
    ## interval_bed feeds a GATK -L intersection (contamination): wrong order loses chromosomes there
    judge "$key" "$s" "$gw" "$( [ "$key" = interval_bed ] && echo FAIL || echo WARN)" "regions"
}

## Function: contig names and lengths of a SAM-style @SQ header, one checksum
sqsig() { grep '^@SQ' "$1" | tr '\t' '\n' | grep -E '^(SN|LN):' | paste - - | md5sum | cut -d' ' -f1; }

## Function: Picard interval list: header must equal the reference dict. chk_ilist <key> <file>
chk_ilist() {
    local key=$1 f=$2 s
    present "$key" "$f" || return 1
    if [ "$(sqsig "$f")" != "$DICT_SIG" ]; then
        fail "$key" "@SQ header differs from the reference dict ($(basename "$DICT")): Picard/GATK will refuse it - rebuild with BedToIntervalList -SD $(basename "$DICT")"
        return 1
    fi
    s=$(grep -v '^@' "$f" | awk -F'\t' 'BEGIN { OFS = "\t" } { print $1, $2, $3 }' | scan_intervals 0)
    judge "$key" "$s" 0 WARN "intervals"
}

## Function: scatter folder: every shard valid, shards do not overlap (overlap = duplicate calls). chk_scatter <key> <dir>
chk_scatter() {
    local key=$1 d=$2 n bad=0 f s
    [ -d "$d" ] || { fail "$key" "folder missing: $d"; return; }
    n=$(find -L "$d" -maxdepth 1 -name '*.interval_list' | wc -l)
    [ "$n" -gt 0 ] || { fail "$key" "no *.interval_list shards in $d"; return; }
    for f in "$d"/*.interval_list; do
        if [ "$(sqsig "$f")" != "$DICT_SIG" ]; then fail "$key" "$(basename "$f"): @SQ header differs from the reference dict"; bad=$((bad + 1)); continue; fi
        s=$(grep -v '^@' "$f" | awk -F'\t' 'BEGIN { OFS = "\t" } { print $1, $2, $3 }' | scan_intervals 0)
        [ "$(sv "$s" bad_contig)$(sv "$s" out_of_bounds)$(sv "$s" bad_interval)" = "000" ] \
            || { fail "$key" "$(basename "$f"): wrong contigs, out of bounds or empty intervals ($s)"; bad=$((bad + 1)); }
    done
    s=$(for f in "$d"/*.interval_list; do grep -v '^@' "$f"; done \
        | awk -F'\t' 'NR == FNR { r[$1] = FNR; next } { print r[$1] "\t" $0 }' "$FAI" - | sort -k1,1n -k3,3n | cut -f2- \
        | awk -F'\t' 'BEGIN { OFS = "\t" } { print $1, $2, $3 }' | scan_intervals 0)
    [ "$(sv "$s" overlaps)" -gt 0 ] && { fail "$key" "$(sv "$s" overlaps) intervals overlap across shards: variants there would be called twice"; bad=$((bad + 1)); }
    [ "$bad" -eq 0 ] && pass "$key" "$n shards, $(sv "$s" n) intervals, $(sv "$s" bp | numfmt --to=si 2>/dev/null) bp, no overlap between shards"
}

## Function: reference FASTA, .fai and .dict
chk_reference() {
    local fa=$1 last end sz bad
    present ref_fasta "$fa" && present ref_fai "$FAI" && present ref_dict "$DICT" || return
    ## the last .fai record tells where the FASTA must end: a shorter file is truncated
    last=$(tail -1 "$FAI")
    end=$(echo "$last" | awk -F'\t' '{ print $3 + $2 + int(($2 + $4 - 1) / $4) * ($5 - $4) }')
    sz=$(stat -L -c %s "$fa")
    if [ "$sz" -lt "$end" ]; then fail ref_fasta "file ends at $sz bytes, .fai expects ≥ $end: FASTA TRUNCATED (or .fai from another FASTA)"
    elif [ $((sz - end)) -gt 2 ]; then fail ref_fasta ".fai does not describe this FASTA ($((sz - end)) bytes unaccounted): samtools faidx again"
    else pass ref_fasta "$(wc -l < "$FAI") contigs, size matches the .fai ($(hsize "$fa"))"; fi
    bad=$(diff <(cut -f1,2 "$FAI") <(grep '^@SQ' "$DICT" | awk -F'\t' '{ for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) s = substr($i, 4); if ($i ~ /^LN:/) l = substr($i, 4) } print s "\t" l }') | grep -c '^[<>]' || true)
    [ "$bad" -eq 0 ] && pass ref_dict "same contigs, lengths and order as the .fai" || fail ref_dict "$bad lines differ from the .fai: dict built from another FASTA"
    if awk -F'\t' '$1 == "chr1"' "$FAI" | grep -q .; then
        [ "$(awk -F'\t' '$1 == "chr1" { print $2 }' "$FAI")" = "$GRCH38_CHR1" ] && pass ref_fasta "GRCh38 (chr1 = $GRCH38_CHR1 bp)" \
            || fail ref_fasta "chr1 length is not GRCh38's $GRCH38_CHR1"
    fi
    ## random access at the start of the first and the end of the last contig
    if tool samtools faidx "$fa" "$(head -1 "$FAI" | cut -f1):1-60" >/dev/null 2>&1 \
       && tool samtools faidx "$fa" "$(echo "$last" | cut -f1):$(echo "$last" | cut -f2)-$(echo "$last" | cut -f2)" >/dev/null 2>&1; then
        pass ref_fasta "random access through the .fai works"
    else fail ref_fasta "samtools faidx cannot read the first/last contig"; fi
    ## full: recompute sequence MD5s and compare with the dict (detects corrupted sequence)
    if [ "$QUICK" = 0 ] && grep -q 'M5:' "$DICT"; then
        tool samtools dict "$fa" 2>/dev/null | grep '^@SQ' | tr '\t' '\n' | grep '^M5:' > "$TMP/m5.new"
        grep '^@SQ' "$DICT" | tr '\t' '\n' | grep '^M5:' > "$TMP/m5.old"
        cmp -s "$TMP/m5.new" "$TMP/m5.old" && pass ref_fasta "sequence MD5s equal the dict (M5)" \
            || fail ref_fasta "sequence MD5s differ from the dict: FASTA content changed or corrupt"
    fi
}

## Function: bwa-mem2 index matches the reference. chk_bwa <dir>
chk_bwa() {
    local d=$1 p ext n l npac n0123 nfai lfai
    [ -d "$d" ] || { fail ref_index_dir "folder missing: $d"; return; }
    p=$(ls "$d"/*.0123 2>/dev/null | head -1); p=${p%.0123}
    [ -n "$p" ] || { fail ref_index_dir "no *.0123 file: not a bwa-mem2 index"; return; }
    for ext in 0123 amb ann bwt.2bit.64 pac; do [ -s "${p}.${ext}" ] || { fail ref_index_dir "missing ${p}.${ext}"; return; }; done
    read -r l n _ < "${p}.ann"
    nfai=$(wc -l < "$FAI"); lfai=$(awk -F'\t' '{ s += $2 } END { print s }' "$FAI")
    [ "$n" = "$nfai" ] && [ "$l" = "$lfai" ] || { fail ref_index_dir "index has $n contigs / $l bp, reference $nfai / $lfai: built from another FASTA"; return; }
    npac=$(stat -L -c %s "${p}.pac"); n0123=$(stat -L -c %s "${p}.0123")
    [ "$npac" -eq $(( l / 4 + 2 )) ] \
        || { fail ref_index_dir ".pac is $npac bytes, expected ~$(( l / 4 + 2 )): truncated"; return; }
    [ "$n0123" -eq $(( 2 * l )) ] || { fail ref_index_dir ".0123 is $n0123 bytes, expected $(( 2 * l )): truncated"; return; }
    pass ref_index_dir "bwa-mem2 index complete ($n contigs, $(hsize "${p}.bwt.2bit.64") .bwt.2bit.64)"
}

## Function: STAR index folder. chk_star <key> <dir>
chk_star() {
    local key=$1 d=$2 f bad
    [ -d "$d" ] || { fail "$key" "folder missing: $d"; return; }
    for f in SA SAindex Genome chrName.txt chrNameLength.txt genomeParameters.txt; do
        [ -s "$d/$f" ] || { fail "$key" "missing $f: incomplete STAR index"; return; }
    done
    [ -s "$d/Log.out" ] && ! grep -q 'finished successfully' "$d/Log.out" && warn "$key" "Log.out has no 'finished successfully': genomeGenerate may not have finished"
    bad=$(awk -F'\t' 'NR == FNR { len[$1] = $2; next } ($1 in len) && len[$1] != $2 { n++ } END { print n + 0 }' "$FAI" "$d/chrNameLength.txt")
    [ "$bad" -gt 0 ] && warn "$key" "$bad contigs have other lengths than ref_fai (STAR built on another genome; fine only if gtf/CTAT match it)"
    pass "$key" "$(wc -l < "$d/chrName.txt") contigs, SA $(hsize "$d/SA")"
}

## Function: GTF. chk_gtf <key> <file>
chk_gtf() {
    local key=$1 f=$2 s
    present "$key" "$f" || return
    chk_gz "$key" "$f" || return
    if [ "$QUICK" = 1 ]; then s=$(zcat -f "$f" | grep -v '^#' | head -2000); else s=$(zcat -f "$f" 2>/dev/null | grep -v '^#'); fi
    echo "$s" | awk -F'\t' 'NR == FNR { ok[$1] = 1; next }   # contigs of ref_fai and of the CTAT genome
        NF != 9 { bad++ } NF == 9 { n++; f[$3]++; if (!($1 in ok)) { nc++; c = $1 } }
        END { printf "%d %d %d %d %d %s\n", n, bad, nc, f["gene"] + 0, f["exon"] + 0, c }' <(cat "$FAI" $GTF_FAI) - > "$TMP/g"
    read -r n bad nc ng ne c < "$TMP/g"
    [ "$bad" -gt 0 ] && { fail "$key" "$bad lines without 9 tab-separated columns"; return; }
    [ "$ne" -gt 0 ] || { fail "$key" "no exon records"; return; }
    [ "$nc" -gt 0 ] && warn "$key" "$nc records on contigs not in the reference (e.g. $c)"
    pass "$key" "$n records parsed ($ng genes, $ne exons$( [ "$QUICK" = 1 ] && echo ', first 2000 lines'))"
}

## Function: every .gz inside a folder decompresses (full mode). chk_dir_gz <key> <dir>
chk_dir_gz() {
    local key=$1 d=$2 n nb
    [ "$QUICK" = 1 ] && return
    n=$(find -L "$d" -type f \( -name '*.gz' -o -name '*.bgz' \) | wc -l)
    [ "$n" -gt 0 ] || return
    find -L "$d" -type f \( -name '*.gz' -o -name '*.bgz' \) -print0 \
        | xargs -0 -P "$THREADS" -I{} sh -c 'gzip -t "$1" 2>/dev/null || echo "$1"' _ {} > "$TMP/badgz"
    nb=$(wc -l < "$TMP/badgz")
    [ "$nb" -eq 0 ] && pass "$key" "all $n compressed files decompress" \
        || fail "$key" "$nb of $n compressed files corrupt, e.g. $(head -1 "$TMP/badgz")"
}

#------------------------------------------------------------------------------
##### Main Script

for f in "${PARAMS_FILES[@]}"; do [ -s "$f" ] || { echo "ERROR: params file not found: $f" >&2; exit 1; }; done
printf 'status\tresource\tdetail\n' > "$REPORT"
FASTA=$(pget ref_fasta); FAI=$(pget ref_fai); DICT=$(pget ref_dict)
[ -z "$FAI" ] && [ -n "$FASTA" ] && FAI="${FASTA}.fai"                   # defaults next to the FASTA
[ -z "$DICT" ] && [ -n "$FASTA" ] && DICT="${FASTA%.*}.dict"
DICT_SIG=""; [ -s "$DICT" ] && DICT_SIG=$(sqsig "$DICT")
GTF_FAI=""; v=$(pget ctat_lib); [ -n "$v" ] && [ -s "$v/ref_genome.fa.fai" ] && GTF_FAI="$v/ref_genome.fa.fai"
[ -n "$FAI" ] || { echo "ERROR: neither ref_fai nor ref_fasta is set in ${PARAMS_FILES[*]}" >&2; exit 1; }
[ -s "$FAI" ] || { echo "ERROR: ref_fai resolves to '$FAI', which does not exist (\${projectDir} = $PROJECT_DIR)" >&2; exit 1; }
for f in "${PARAMS_FILES[@]}"; do
    v=$(yget "$f" ref_fai); [ -n "$v" ] && [ "$v" != "$FAI" ] && echo "WARNING: $f uses another ref_fai ($v): checking against $FAI"
done

## tools: native, else the align container
SIF=""; RUNTIME=""; BIND=""
if ! { command -v bcftools && command -v bgzip && command -v samtools; } >/dev/null 2>&1; then
    CDIR=$(pget container_dir); CNAME=$(pget container_align)
    [ -z "$CNAME" ] && CNAME=$(grep -E '^[[:space:]]*container_align[[:space:]]*=' "$NF_CONFIG" 2>/dev/null | head -1 | sed -E "s/.*=[[:space:]]*'([^']+)'.*/\1/")
    SIF="${CDIR}/${CNAME}"
    [ -s "$SIF" ] || { echo "ERROR: bcftools/bgzip/samtools not on PATH and no align container at $SIF" >&2; exit 1; }
    RUNTIME=$(command -v singularity || command -v apptainer) || { echo "ERROR: singularity/apptainer not found" >&2; exit 1; }
    ## bind the real top-level folders of every resource (symlinks resolved)
    BIND=$(for k in ref_fasta ref_index_dir $VCF_KEYS $BED_KEYS $ILIST_KEYS $SCATTER_KEYS $GTF_KEYS $GZ_KEYS sequenza_gc_wiggle; do v=$(pget "$k"); [ -n "$v" ] && [ -e "$v" ] && readlink -f "$v"; done \
        | awk -F/ 'NF > 2 { print "/" $2 "/" $3 } NF == 2 { print "/" $2 }' | sort -u | paste -sd,)
    BIND=${BIND:+-B $BIND}
fi

echo "PAPIO reference check ($( [ "$QUICK" = 1 ] && echo quick || echo full ))"
echo "  params : ${PARAMS_FILES[*]}"; echo "  \${projectDir} : $PROJECT_DIR"
echo "  tools  : ${SIF:-native PATH}"
echo "  report : $REPORT"
START=$(date +%s)

section "Reference genome"
chk_reference "$FASTA"
v=$(pget ref_index_dir); [ -n "$v" ] && chk_bwa "$v"

section "VCF resources"
declare -A SEEN
for k in $VCF_KEYS; do
    v=$(pget "$k"); [ -z "$v" ] && continue
    [ -n "${SEEN[$v]:-}" ] && { echo "  (same file as ${SEEN[$v]}) $k"; continue; }; SEEN[$v]=$k
    t0=$(date +%s); chk_vcf "$k" "$v"; t=$(( $(date +%s) - t0 )); [ "$t" -gt 60 ] && echo "        ($k: ${t}s)"
done

section "BED and interval lists"
for k in $BED_KEYS; do
    v=$(pget "$k"); [ -z "$v" ] && continue
    case $k in interval_bed|call_regions_gz|tmb_coding_bed|gene_bed|arm_bed) gw=1 ;; *) gw=0 ;; esac
    chk_bed "$k" "$v" "$gw"
done
[ -n "$DICT" ] && for k in $ILIST_KEYS; do v=$(pget "$k"); [ -n "$v" ] && chk_ilist "$k" "$v"; done
[ -n "$DICT" ] && for k in $SCATTER_KEYS; do v=$(pget "$k"); [ -n "$v" ] && chk_scatter "$k" "$v"; done
v=$(pget rrna_interval_list); [ -n "$v" ] && present rrna_interval_list "$v" \
    && { grep -q '^@SQ' "$v" && pass rrna_interval_list "$(grep -vc '^@' "$v") intervals" || fail rrna_interval_list "no @SQ header"; }

section "CNV, MSI, purity, sample identity"
v=$(pget msisensor_list)
if [ -n "$v" ] && present msisensor_list "$v"; then
    head -1 "$v" | grep -q '^chromosome' || fail msisensor_list "first line is not the MSIsensor header"
    ## list format must match the msisensor-pro that reads it: up to 1.2 the list has repeat_unit_binary columns,
    ## from 1.3 it has not; with the other format msisensor-pro exits 0 and writes no result
    if head -1 "$v" | grep -qw repeat_unit_binary; then fmt="with repeat_unit_binary (msisensor-pro ≤ 1.2)"; want=old
    else fmt="without repeat_unit_binary (msisensor-pro ≥ 1.3)"; want=new; fi
    mv=$(msi_version)
    if [ -z "$mv" ]; then
        warn msisensor_list "list format $fmt; could not run msisensor-pro to compare: the list must come from the same msisensor-pro version (the other format gives empty MSI results without an error)"
    else
        have=$(echo "$mv" | awk -F. '{ print ($1 > 1 || ($1 == 1 && $2 >= 3)) ? "new" : "old" }')
        [ "$have" = "$want" ] && pass msisensor_list "list format matches msisensor-pro v$mv" \
            || fail msisensor_list "list format $fmt, but the pipeline's msisensor-pro is v$mv: MSI results would be empty without an error - rebuild the list with 'msisensor-pro scan -d <ref_fasta> -o <list>' from the msisensor-pro container"
    fi
    s=$(awk -F'\t' 'BEGIN { OFS = "\t" }
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "repeat_unit_length") u = i; if ($i == "repeat_times") t = i }; next }
        { print $1, $2, $2 + $u * $t }' "$v" | scan_intervals 1 | sed 's/unordered=[0-9]*/unordered=0/; s/overlaps=[0-9]*/overlaps=0/')
    judge msisensor_list "$s" 1 WARN "microsatellites"
fi
v=$(pget sequenza_gc_wiggle)
if [ -n "$v" ] && present sequenza_gc_wiggle "$v" && chk_gz sequenza_gc_wiggle "$v"; then
    zcat -f "$v" | grep -o 'chrom=[^ ]*' | cut -d= -f2 | sort -u > "$TMP/wc"
    nm=$(grep -cvxF -f <(cut -f1 "$FAI") "$TMP/wc" || true)
    [ "$nm" -eq 0 ] && pass sequenza_gc_wiggle "$(wc -l < "$TMP/wc") contigs, names match" || fail sequenza_gc_wiggle "$nm contigs not in the reference"
fi
v=$(pget cnvkit_pon)
if [ -n "$v" ] && present cnvkit_pon "$v"; then
    head -1 "$v" | grep -q $'^chromosome\tstart\tend\tgene' && pass cnvkit_pon "$(($(wc -l < "$v") - 1)) bins" \
        || fail cnvkit_pon "not a CNVkit .cnn (header chromosome/start/end/gene)"
fi
v=$(pget somalier_1kg_dir)
if [ -n "$v" ]; then
    n=$(find -L "$v" -name '*.somalier' 2>/dev/null | wc -l)
    [ "$n" -ge 2500 ] && pass somalier_1kg_dir "$n profiles" || warn somalier_1kg_dir "$n profiles (1000 Genomes has 2504): incomplete unpack?"
fi
v=$(pget verifybamid_db); svd=$(pget verifybamid_svd); svd=${svd:-hgdp.100k.b38.vcf.gz.dat}
if [ -n "$v" ]; then
    ok=1; for e in UD mu bed V; do [ -s "${v}/${svd}.${e}" ] || { fail verifybamid_db "missing ${v}/${svd}.${e}"; ok=0; }; done
    [ "$ok" = 1 ] && pass verifybamid_db "${svd}.{UD,mu,bed,V} present"
fi

section "Annotation"
v=$(pget vep_cache_dir); ver=$(pget vep_cache_version); ver=${ver:-115}
if [ -n "$v" ]; then
    c="$v/homo_sapiens/${ver}_GRCh38"
    if [ ! -s "$c/info.txt" ]; then fail vep_cache_dir "no $c/info.txt (vep_cache_version=$ver)"
    else
        nc=$(find "$c" -mindepth 1 -maxdepth 1 -type d | wc -l)
        ## one folder per primary chromosome of the reference (VEP names them without 'chr')
        miss=$(awk -F'\t' '$1 ~ /^(chr)?([0-9]+|X)$/ { sub(/^chr/, "", $1); print $1 }' "$FAI" \
            | while read -r x; do [ -d "$c/$x" ] || printf '%s ' "$x"; done)
        if [ -z "$miss" ]; then pass vep_cache_dir "release ${ver}_GRCh38, $nc chromosome folders"
        else fail vep_cache_dir "chromosome folders missing: $miss(incomplete unpack)"; fi
        chk_dir_gz vep_cache_dir "$c"
    fi
fi
v=$(pget vep_plugins_dir); [ -n "$v" ] && { [ -s "$v/NMD.pm" ] && pass vep_plugins_dir NMD.pm || warn vep_plugins_dir "NMD.pm missing"; }
v=$(pget annotsv_dir)
if [ -n "$v" ]; then
    if [ -d "$v/Annotations_Human" ] || [ -d "$v/share/AnnotSV/Annotations_Human" ]; then pass annotsv_dir "Annotations_Human present ($(du -sh "$v" 2>/dev/null | cut -f1))"
    else fail annotsv_dir "no Annotations_Human folder in $v"; fi
    chk_dir_gz annotsv_dir "$v"
fi

section "RNA"
for k in $GTF_KEYS; do v=$(pget "$k"); [ -n "$v" ] && chk_gtf "$k" "$v"; done
v=$(pget star_index); [ -n "$v" ] && chk_star star_index "$v"
v=$(pget ctat_lib)
if [ -n "$v" ]; then
    ok=1; for f in ref_genome.fa ref_genome.fa.fai ref_annot.gtf; do [ -s "$v/$f" ] || { fail ctat_lib "missing $f"; ok=0; }; done
    [ "$ok" = 1 ] && pass ctat_lib "ref_genome.fa, .fai, ref_annot.gtf present"
    [ -d "$v/ref_genome.fa.star.idx" ] && chk_star ctat_lib/star.idx "$v/ref_genome.fa.star.idx"
fi
v=$(pget refflat)
if [ -n "$v" ] && present refflat "$v"; then
    b=$(awk -F'\t' 'NF != 11 { n++ } END { print n + 0 }' "$v")
    [ "$b" -eq 0 ] && pass refflat "$(wc -l < "$v") transcripts" || fail refflat "$b lines without 11 columns"
fi
v=$(pget salmon_transcripts)
if [ -n "$v" ] && present salmon_transcripts "$v"; then
    r=$(awk '/^>/ { if (h && !l) e++; h = 1; l = 0; n++; next } { l += length($0) } END { if (h && !l) e++; print n + 0, e + 0 }' "$v")
    [ "${r#* }" -eq 0 ] && pass salmon_transcripts "${r% *} transcripts" || fail salmon_transcripts "${r#* } empty sequences (truncated?)"
fi
v=$(pget trust4_ref_dir)
[ -n "$v" ] && { [ -s "$v/hg38_bcrtcr.fa" ] && [ -s "$v/human_IMGT+C.fa" ] && pass trust4_ref_dir "both FASTAs present" || fail trust4_ref_dir "hg38_bcrtcr.fa or human_IMGT+C.fa missing"; }
v=$(pget fusioncatcher_db)
if [ -n "$v" ]; then
    [ -d "$v" ] && [ "$(ls -A "$v" | wc -l)" -gt 10 ] && pass fusioncatcher_db "$(ls -A "$v" | wc -l) files" || fail fusioncatcher_db "missing or nearly empty: $v"
fi

section "Other files"
for k in $GZ_KEYS; do
    v=$(pget "$k"); [ -z "$v" ] && continue
    present "$k" "$v" && chk_gz "$k" "$v" && pass "$k" "$(hsize "$v")$( [ "$QUICK" = 0 ] && echo ', decompresses')"
    [ "$k" = roh_af_file ] && chk_index "$k" "$v"
done
for k in $TEXT_KEYS; do
    v=$(pget "$k"); [ -z "$v" ] && continue
    present "$k" "$v" && pass "$k" "$(wc -l < "$v") lines"
done

echo
echo "Summary: ${N_PASS} PASS, ${N_WARN} WARN, ${N_FAIL} FAIL   ($(( ($(date +%s) - START) / 60 )) min)   report: $REPORT"
[ "$N_FAIL" -eq 0 ] || { echo "Fix the FAIL items (re-copy or rebuild those files) before launching."; exit 1; }
echo "All checked resources are complete and consistent."