#!/usr/bin/env bash
# Author: Pankaj Chauhan
# Purpose: One table of every scored call (four callers, Mutect2-anchored and union consensus)
#          and every truth variant, labelled TP / FP / FN, for the supplementary consensus figure.
#          Reads the vcfeval folders written by README Appendix B, section 11 (main score).
# Usage  : BCF="singularity exec -B $PIPE -B $DATA $E/bcftools_cnvkit_vep_snpeff.sif bcftools" \
#          bash consensus_sets.sh <anchored_benchmark_dir> <union_benchmark_dir> [out.tsv]
#          e.g. bash consensus_sets.sh $OUT_S/benchmark $OUT_U/benchmark consensus_sets.tsv

set -euo pipefail

###### GLOBAL VARIABLES
ANCH=${1:?usage: consensus_sets.sh <anchored_benchmark_dir> <union_benchmark_dir> [out.tsv]}
UNION=${2:?usage: consensus_sets.sh <anchored_benchmark_dir> <union_benchmark_dir> [out.tsv]}
OUT=${3:-consensus_sets.tsv}
BCF=${BCF:?set BCF to the bcftools command (README section 9.0)}
SCORE=main                                    # README 11.3: main score (Unclassified sites dropped)
# label in the figure | benchmark folder | score_somatic label
SETS="Mutect2|$ANCH|mutect2_pass
Strelka2|$ANCH|strelka2_pass
MuSE|$ANCH|muse_pass
VarScan2|$ANCH|varscan_pass
Mutect2-anchored|$ANCH|final_pass
Union|$UNION|final_pass"

##### Functions
die () { echo "ERROR: $*" >&2; exit 1; }

# print "<set>\t<status>\t<type>\tchrom:pos:ref:alt" for one vcfeval file
rows () {   # rows <set> <status> <vcf>
    $BCF query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$3" \
      | awk -F'\t' -v s="$1" -v st="$2" 'BEGIN{OFS="\t"}
          { t = (length($3) == 1 && length($4) == 1) ? "SNV" : "indel"
            print s, st, t, $1":"$2":"$3":"$4 }'
}

##### Main Script
[ -d "$ANCH" ]  || die "anchored benchmark folder not found: $ANCH"
[ -d "$UNION" ] || die "union benchmark folder not found: $UNION"

echo -e "set\tstatus\ttype\tvariant" > "$OUT"
while IFS='|' read -r NAME DIR LAB; do
    V="$DIR/vcfeval_${LAB}_${SCORE}"
    for f in tp-baseline.vcf.gz fp.vcf.gz fn.vcf.gz; do
        [ -s "$V/$f" ] || die "missing $V/$f (run README section 11 for $LAB in $DIR)"
    done
    # true calls in the truth representation, so they match across call sets
    rows "$NAME" TP "$V/tp-baseline.vcf.gz" >> "$OUT"
    rows "$NAME" FP "$V/fp.vcf.gz"          >> "$OUT"
    rows "$NAME" FN "$V/fn.vcf.gz"          >> "$OUT"
    echo "$NAME: $(grep -c "^$NAME	TP" "$OUT") TP, $(grep -c "^$NAME	FP" "$OUT") FP, $(grep -c "^$NAME	FN" "$OUT") FN"
done <<< "$SETS"

gzip -f "$OUT"
echo "Done: ${OUT}.gz ($(zcat "${OUT}.gz" | tail -n +2 | wc -l) rows). Send this file for the figure."