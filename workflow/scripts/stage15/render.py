"""Read a finished batch, write a new independent figure directory, then stop."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial

from .annotations import Atlas
from .audit import audit
from .combinations import combinations, plans
from .evidence import Evidence, describe_regions
from .focus import draw_regions
from .genome import Panel, checked_scan
from .local_data import mutations
from .manhattan import grids, multi, single
from .materials import summarize_materials
from .peaks import PEAK_FIELDS, add_candidates, include, track
from .population import (REGION_COLUMNS, anchor_values, effect_tables, landscape, phenotype,
                         phenotype_grid, phenotype_matrix, shared_regions)
from .source import Batch
from .report import index, methods, overview, selection_book, supplement
from .style import write_tsv


PRIMARY = {"manhattan", "grid", "locus", "gene"}
COMPARISON = {"model_compare", "audit"}
ANCHORS = {"effects", "tables"}


@lru_cache(maxsize=1)
def load_panel(prefix, count, markers):
    # Per process, reuse the same immutable BIM index for successive traits.
    return Panel(prefix, count, markers)


def requested_models(opts):
    models = []
    if set(opts.plots) & PRIMARY:
        models.append(opts.model)
    if set(opts.plots) & COMPARISON:
        models.extend(opts.compare_models)
    if set(opts.plots) & ANCHORS:
        models.append("rmvp_mlm")
    return list(dict.fromkeys(models))


def draw_trait(t, batch, atlas, dest, regions):
    opts = atlas.opts
    qtls = [r for r in batch.master if r["Trait"] == t]
    models = requested_models(opts)
    tier12 = [r for r in qtls if include(r, opts) and r["Evidence_Tier"] != "Tier 3"]
    tracks, anchors = {}, {}
    ev = Evidence(batch, t, atlas, tier12)
    if "phenotype" in opts.plots:
        phenotype(batch, atlas, t, dest)
    if models:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"])
    if set(opts.plots) & {"gene", "locus", "tables"}:
        changes = mutations(batch, t, ev.genes, panel)
        ev.annotate_variants(changes)
    for model in models:
        print(f"Checking {t}  {model}", flush=True)
        scan = checked_scan(batch, t, model, panel)
        primary = model == opts.model
        compare = set(opts.plots) & COMPARISON and model in opts.compare_models
        if compare or (primary and set(opts.plots) & PRIMARY):
            tr = track(batch, panel, scan, opts, atlas, t, model, qtls)
            add_candidates(tr.peaks, ev.candidates)
            tracks[model] = tr
            write_tsv(dest/"02_Peak_Tables"/f"{t}_{model}_Peaks.tsv", PEAK_FIELDS, tr.peaks)
            if primary and "manhattan" in opts.plots:
                single(tr, batch.qc, atlas, dest)
            if primary and set(opts.plots) & {"locus", "gene"}:
                draw_regions(batch, atlas, ev, tier12, panel, scan, tr.peaks, changes, dest)
        if model == "rmvp_mlm" and set(opts.plots) & ANCHORS:
            anchors = anchor_values(regions, panel, scan, t)
        del scan
    if "model_compare" in opts.plots:
        multi([tracks[m] for m in opts.compare_models], batch.qc, opts,
              dest/"04_Model_Comparison"/f"{t}_Models", atlas.title(t), compare=True)
    ev.peaks = [r for tr in tracks.values() for r in tr.peaks]
    print(f"Finished {t}", flush=True)
    return (tracks[opts.model] if "grid" in opts.plots else None), anchors, ev


def render(run, cfg, digest, preflight, opts, dest, workers, dry):
    batch = Batch(run, cfg, digest, preflight, workers)
    atlas = Atlas(opts, batch.samples, batch.groups)
    if opts.marker_plan and "stacking" not in opts.plots:
        raise ValueError("A marker plan requires the stacking module")
    marker_groups = plans(opts)
    for t in opts.traits:
        for model in requested_models(opts):
            for suffix in (".gwas.tsv", ".lambda.json"):
                file = batch.stem(t, model).parent/(batch.stem(t, model).name+suffix)
                if not file.is_file():
                    raise ValueError(f"Missing model input: {file}")
    print(f"Validated {len(batch.master)} QTLs, {len(batch.candidates)} candidates, "
          f"{len(batch.samples)} samples. Selected {', '.join(opts.traits)}", flush=True)
    if dry:
        print("Dry run. Large SNP files will be checked while drawing.")
        return
    dest.mkdir(parents=True, exist_ok=False)
    qtls = [r for r in batch.master if r["Trait"] in opts.traits and include(r, opts)
            and r["Evidence_Tier"] != "Tier 3"]
    regions = shared_regions(qtls, atlas.family)
    draw = partial(draw_trait, batch=batch, atlas=atlas, dest=dest, regions=regions)
    count = min(workers, len(opts.traits))
    if count == 1:
        results = list(map(draw, opts.traits))
    else:
        with ProcessPoolExecutor(max_workers=count) as pool:
            results = list(pool.map(draw, opts.traits))
    if "grid" in opts.plots:
        grids([r[0] for r in results], batch, opts, dest)
    if "phenotype" in opts.plots and len(opts.traits) > 1:
        phenotype_grid(batch, atlas, dest)
    contents = [r[2] for r in results]
    known = [r for ev in contents for r in ev.known]
    candidates = [r for ev in contents for r in ev.candidates if int(r["Evidence_Tier"][-1]) in opts.tiers]
    folder = dest/"07_Shared_Regions"
    if set(opts.plots) & {"landscape", "tables", "effects"}:
        describe_regions(regions, qtls, known, candidates, atlas)
        write_tsv(folder/"Shared_Regions.tsv", REGION_COLUMNS, regions)
    if "landscape" in opts.plots:
        landscape(regions, qtls, atlas, folder)
    if "correlation" in opts.plots:
        phenotype_matrix(batch, opts, folder)
    if set(opts.plots) & ANCHORS:
        anchors = {k: v for _, part, _ in results for k, v in part.items()}
        effects = effect_tables(regions, anchors, opts, folder)
    if set(opts.plots) & {"differentiation", "pyramiding", "tables"}:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"])
        freq, top = summarize_materials(batch, atlas, panel, qtls, known, candidates, dest/"08_Alleles", workers)
    if "stacking" in opts.plots:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"])
        combinations(batch, atlas, panel, qtls, dest/"08_Alleles/Stacking", marker_groups)
    if "audit" in opts.plots:
        compared = [r for ev in contents for r in ev.peaks if r["Model"] in opts.compare_models]
        audit(batch, opts, contents, compared, dest/"09_Audit")
    qc_rows = overview(batch, atlas)
    selection_book(dest, qc_rows, contents)
    if "tables" in opts.plots:
        folder = dest/"10_Supplement"
        supplement(batch, opts, qc_rows, known, candidates, effects, freq, top, folder, regions)
        (folder/"Methods_CN_EN.md").write_text(methods(batch, atlas, qc_rows), encoding="utf-8")
    index(batch, atlas, qc_rows, dest)
    print(f"Stage 15 completed in {dest}", flush=True)
