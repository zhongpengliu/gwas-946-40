"""Collect only the selected QQ plots and LD windows reported by this batch."""
from pathlib import Path
import shutil

from PIL import Image

from workflow.tables import table
from .style import write_tsv


def copy_checked(source, target):
    if source.suffix == ".png":
        with Image.open(source) as im:
            if im.format != "PNG":
                raise ValueError(f"Invalid QQ PNG: {source}")
            im.verify()
    else:
        with source.open("rb") as f:
            header = f.read(5)
            f.seek(max(0, source.stat().st_size-1024))
            if header != b"%PDF-" or b"%%EOF" not in f.read():
                raise ValueError(f"Incomplete LD PDF: {source}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with source.open("rb") as src, target.open("xb") as dst:
        shutil.copyfileobj(src, dst)


def collect(batch, traits, folder):
    folder.mkdir(parents=True, exist_ok=False)
    rows = []
    for t in traits:
        for model in batch.scans[t]:
            src = batch.out/"Stage04_SingleLocus_LMM/figures"/f"{model}.{t}_qq.png"
            copy_checked(src, folder/t/src.name)
            rows.append(dict(Trait=t, Type="QQ", Model=model, Status="OK", Source=src.relative_to(batch.out)))
        if not batch.cfg["models"]["ldblockshow"]:
            rows.append(dict(Trait=t, Type="LD", Status="DISABLED"))
            continue
        ld = batch.base(t)/"Stage09_FineMapping_Audit/ldblock"
        _, entries = table(ld/"ldblock_manifest.tsv", ["window","QTL_ID","region","status","pdf_path"])
        seen = set()
        for entry in entries:
            name, status = entry["window"], entry["status"]
            if name in seen or Path(name).name != name or not name or status not in ("OK","INSUFFICIENT_SNPS"):
                raise ValueError(f"Invalid LD manifest entry: {t} {name}")
            seen.add(name)
            row = dict(Trait=t, Type="LD", QTL_ID=entry["QTL_ID"], Window=name, Region=entry["region"], Status=status)
            if status=="OK":
                src = ld/(name+".pdf")
                if Path(entry["pdf_path"]).name != src.name:
                    raise ValueError(f"LD window and PDF differ: {t} {name}")
                copy_checked(src, folder/t/src.name)
                row["Source"] = src.relative_to(batch.out)
            rows.append(row)
        if not entries:
            rows.append(dict(Trait=t, Type="LD", Status="NO_PLOTS_REQUESTED_OR_NO_WINDOWS"))
    write_tsv(folder/"Sources.tsv", "Trait Type Model QTL_ID Window Region Status Source".split(), rows)
