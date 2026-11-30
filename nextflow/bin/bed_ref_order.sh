#!/usr/bin/env bash
#------------------------------------------------------------------------------
# Author : Pankaj Chauhan
# Purpose: Write a BED's regions (first 3 columns) in reference order (contig order of
#          the .fai, then start), dropping header lines and contigs not in the reference.
#          GATK intersects -L lists in step and needs reference order; an alphabetically
#          sorted BED (chr1, chr10, chr2 ...) silently loses chr2-chr9.
# Usage  : bed_ref_order.sh <in.bed[.gz]> <ref.fa.fai> <out.bed>
#------------------------------------------------------------------------------
set -euo pipefail

###### GLOBAL VARIABLES
IN=${1:?BED}; FAI=${2:?reference .fai}; OUT=${3:?output BED}

##### Main Script
{ case $IN in *.gz) zcat "$IN" ;; *) cat "$IN" ;; esac; } \
  | awk 'BEGIN { OFS = "\t" } NR == FNR { rank[$1] = NR; next }
         !/^(#|track|browser)/ && NF >= 3 && ($1 in rank) { print rank[$1], $1, $2, $3 }' "$FAI" - \
  | sort -k1,1n -k3,3n | cut -f2- > "$OUT"
[ -s "$OUT" ] || { echo "ERROR: no region of $IN is on a reference contig ($FAI)" >&2; exit 1; }
