#!/usr/bin/env bash
set -euo pipefail
# Input is one extracted VCF. Keep the per-trait CSV and HTML reports with the annotated VCF.
sif="$1"
bind="$2"
bed="$3"
vcf="$4"
database="$5"
annotated="$6"
threads="$7"

if [ ! -s "$bed" ]; then
    cp "$vcf" "$annotated"
    exit 0
fi

cd "$(dirname "$vcf")"
ln -s "$database/snpEff.config" snpEff.config
ln -s "$database/data" data
"${8:-singularity}" exec -B "$bind" "$sif" java -XX:ActiveProcessorCount="$threads" -Xmx12g \
    -jar /opt/snpEff/snpEff.jar ann -c ./snpEff.config -i vcf -ud 2000 \
    -csvStats tier12_ann.csv -htmlStats tier12_ann.html \
    -o vcf msu7 tier12.vcf > "$annotated.tmp"
mv "$annotated.tmp" "$annotated"
