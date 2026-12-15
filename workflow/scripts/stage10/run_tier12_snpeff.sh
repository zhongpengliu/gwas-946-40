#!/usr/bin/env bash
set -euo pipefail
SIF="$1"; BIND="$2"; BED="$3"; VCF_GZ="$4"; DB_DIR="$5"; WORKDIR="$6"; OUT_ANN="$7"
SING="singularity exec -B ${BIND} ${SIF}"
mkdir -p "$WORKDIR" "$(dirname "$OUT_ANN")"
TMP_ANN="${OUT_ANN}.tmp"

if [ ! -s "$BED" ]; then
    $SING bcftools view -h "$VCF_GZ" > "$TMP_ANN"
    mv -f "$TMP_ANN" "$OUT_ANN"
    exit 0
fi

ln -sfn "$DB_DIR/snpEff.config" "$WORKDIR/snpEff.config"
ln -sfn "$DB_DIR/data" "$WORKDIR/data"
$SING bcftools view -R "$BED" -O v -o "$WORKDIR/tier12.vcf" "$VCF_GZ"
(
    cd "$WORKDIR"
    $SING java -Xmx12g -jar /opt/snpEff/snpEff.jar ann \
        -c ./snpEff.config -i vcf -ud 2000 \
        -csvStats tier12_ann.csv -htmlStats tier12_ann.html \
        -o vcf msu7 tier12.vcf > "$TMP_ANN"
)
mv -f "$TMP_ANN" "$OUT_ANN"
