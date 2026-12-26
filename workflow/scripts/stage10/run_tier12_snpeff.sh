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

if [[ -e "$annotated" || -L "$annotated" ]]; then
    echo "Output exists: $annotated" >&2
    exit 1
fi
if [[ ! -s "$bed" ]]; then
    cp "$vcf" "$annotated"
    exit 0
fi

# Run from the immutable database. A failed Java process cannot block a fresh attempt.
script_dir=$(cd "$(dirname "$0")" && pwd)
work=$(cd "$(dirname "$vcf")" && pwd)
vcf="$work/$(basename "$vcf")"
pending=$(mktemp -d "$work/.snpeff.XXXXXXXX")
(
    cd "$database"
    "${8:-singularity}" exec -B "$bind" "$sif" java -XX:ActiveProcessorCount="$threads" -Xmx12g \
        -jar /opt/snpEff/snpEff.jar ann -noLog -c ./snpEff.config -i vcf -ud 2000 \
        -csvStats "$pending/tier12_ann.csv" -htmlStats "$pending/tier12_ann.html" \
        -o vcf rice_panel "$vcf" > "$pending/annotated.vcf"
)
"${9:-python3}" "$script_dir/check_tier12.py" "$bed" "$vcf" "$pending/annotated.vcf"
mv "$pending"/tier12_ann* "$work/"
mv "$pending/annotated.vcf" "$annotated"
rmdir "$pending"
