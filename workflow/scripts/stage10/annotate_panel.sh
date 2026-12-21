#!/usr/bin/env bash
# Stage10, one chromosome. Site-only SnpEff annotations for arbitrary Stage15 windows.
# Check the indexed record count in the log. Stage11 still uses the original Tier 1/2 VCF.
set -euo pipefail
sif=$1
bind=$2
database=$3
vcf=$4
chrom=$5
out=$6
threads=$7
if [[ -e "$out" || -e "$out.tbi" ]]; then
    echo "Output exists: $out" >&2
    exit 1
fi
cd "$database"
container=("${8:-singularity}" exec -B "$bind" "$sif")
expected=$("${container[@]}" bcftools index -s "$vcf" | awk -v c="$chrom" '$1==c {print $3}')
[[ "$expected" =~ ^[0-9]+$ ]]
# Separate Java and BGZF workers. A failed extraction or annotation fails the whole rule.
"${container[@]}" bcftools view -G -r "$chrom" -Ov "$vcf" |
    "${container[@]}" java -XX:ActiveProcessorCount="$(( threads>2 ? threads-2 : 1 ))" -Xmx12g \
    -jar /opt/snpEff/snpEff.jar ann -noStats -noLog -c ./snpEff.config -i vcf -ud 2000 -o vcf msu7 |
    "${container[@]}" bgzip -c > "$out"
"${container[@]}" bcftools index -t "$out"
actual=$("${container[@]}" bcftools index -n "$out")
echo "$chrom expected $expected annotated $actual"
[[ "$actual" == "$expected" ]]
