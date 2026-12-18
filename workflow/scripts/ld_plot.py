"""Run LDBlockShow and verify its requested files. Stage 03 also requests a PNG."""
import argparse
from pathlib import Path
import subprocess


def render(command, vcf, region, prefix, *, png=False, timeout=None):
    pdf = Path(f"{prefix}.pdf")
    image = Path(f"{prefix}.png")
    if pdf.exists() or image.exists() or pdf.is_symlink() or image.is_symlink():
        raise FileExistsError(f"LD plot already exists: {prefix}")
    cmd = [*command, "-InVCF", str(vcf), "-Region", region, "-BlockType", "2",
           "-OutPut", str(prefix), "-OutPdf"]
    if png:
        cmd.append("-OutPng")
    subprocess.run(cmd, check=True, timeout=timeout)

    # Some wrappers exit zero even if the SVG conversion failed.
    with pdf.open("rb") as stream:
        if stream.read(5) != b"%PDF-":
            raise ValueError(f"Not a PDF: {pdf}")
        stream.seek(max(0, pdf.stat().st_size - 128))
        if not stream.read().rstrip().endswith(b"%%EOF"):
            raise ValueError(f"Truncated PDF: {pdf}")
    subprocess.run(["pdfinfo", str(pdf)], check=True, stdout=subprocess.DEVNULL)
    if png:
        from PIL import Image
        with Image.open(image, formats=["PNG"]) as plot:
            plot.verify()
    return pdf


def main():
    import pysam

    p = argparse.ArgumentParser(description="Plot the Stage 03 reference interval, with no thinning.")
    p.add_argument("--vcf", type=Path, required=True)
    p.add_argument("--region", required=True)
    p.add_argument("--prefix", type=Path, required=True)
    p.add_argument("--done", type=Path, required=True)
    p.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    args = p.parse_args()
    if args.done.exists():
        raise FileExistsError(args.done)
    with pysam.TabixFile(str(args.vcf)) as indexed:
        sites = indexed.fetch(region=args.region) if args.region.split(":")[0] in indexed.contigs else iter(())
        enough = next(sites, None) is not None and next(sites, None) is not None
    status = "INSUFFICIENT_SNPS"
    if enough:
        render(args.command, args.vcf, args.region, args.prefix, png=True)
        status = "GLOBAL_LDBLOCK_OK"
    print(args.region, status)
    with args.done.open("x") as out:
        print(status, file=out)


if __name__ == "__main__":
    main()
