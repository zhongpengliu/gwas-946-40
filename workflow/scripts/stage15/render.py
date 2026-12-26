"""Read a finished batch, write a new independent figure directory, then stop."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial

from workflow.genome_meta import load_ricepilaf_id_aliases
from .annotations import Atlas
from . import forest, panels
from .catalog_view import catalog_track
from .audit import audit
from .combinations import combinations, plans
from .evidence import Evidence, describe_regions
from .focus import draw_regions
from .genome import Panel, checked_scan
from .variant_context import VariantContext
from .manhattan import grids, multi, single
from .materials import summarize_materials
from .peaks import PEAK_FIELDS, add_candidates, include, track
from .population import (REGION_COLUMNS, anchor_values, effect_tables, landscape, phenotype,
                         phenotype_grid, phenotype_matrix, shared_regions)
from .source import Batch
from .report import index, methods, overview, selection_book, supplement
from .style import write_tsv
from .supplement_files import collect


PRIMARY = {"manhattan", "grid", "locus", "gene", "panels"}
COMPARISON = {"model_compare", "audit"}
ANCHORS = {"effects", "tables"}
MLM = ANCHORS | {"forest", "catalog", "panels"}


def selected_regions(qtls, opts):
    return [r for r in qtls if r["Trait"] in opts.traits and include(r, opts)
            and r["Evidence_Tier"] != "Tier 3"]


@lru_cache(maxsize=1)
def load_panel(prefix, count, markers, ref_fasta="", chrom_map=""):
    # Per process, configure assembly bounds and reuse the immutable BIM index.
    from .genome import configure_source_geometry
    configure_source_geometry(prefix, ref_fasta, chrom_map, before_options=False)
    return Panel(prefix, count, markers)


def requested_models(opts):
    models = []
    if set(opts.plots) & PRIMARY:
        models.append(opts.model)
    if set(opts.plots) & COMPARISON:
        models.extend(opts.compare_models)
    if set(opts.plots) & MLM or opts.detail_genes:
        models.append("rmvp_mlm")
    return list(dict.fromkeys(models))


def draw_trait(t, batch, atlas, dest, regions, markers, targets):
    opts = atlas.opts
    qtls = [r for r in batch.master if r["Trait"] == t]
    models = requested_models(opts)
    tier12 = selected_regions(qtls, opts)
    tracks, anchors = {}, {}
    ev = Evidence(batch, t, atlas, tier12)
    ev.local_p = {}
    ev.forest = []
    ev.catalog = None
    if "phenotype" in opts.plots:
        phenotype(batch, atlas, t, dest)
    if models:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"], batch.cfg.get("input", {}).get("ref_fasta", ""), batch.cfg.get("input", {}).get("chrom_map", ""))
    if set(opts.plots) & {"gene", "locus", "tables"}:
        changes = VariantContext(batch, t, ev.genes, panel)
        ev.annotate_variants(changes)
    for model in models:
        print(f"Checking {t}  {model}", flush=True)
        scan = checked_scan(batch, t, model, panel)
        primary = model == opts.model
        compare = set(opts.plots) & COMPARISON and model in opts.compare_models
        if primary:
            ev.local_p = {sid: scan.p[panel.region(*spec["bounds"])] for sid,spec in targets.items()}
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
        if model == "rmvp_mlm" and markers:
            ev.forest = forest.estimates(markers, t, panel, scan)
        if model == "rmvp_mlm" and "catalog" in opts.plots:
            ev.catalog = catalog_track(t, batch, opts, ev, tier12, panel, scan, dest/"11_Catalog")
            single(ev.catalog, batch.qc, atlas, dest)
        del scan
    if "model_compare" in opts.plots:
        multi([tracks[m] for m in opts.compare_models], batch.qc, opts,
              dest/"04_Model_Comparison"/f"{t}_Models", atlas.title(t), compare=True)
    ev.peaks = [r for tr in tracks.values() for r in tr.peaks]
    print(f"Finished {t}", flush=True)
    return (tracks[opts.model] if set(opts.plots) & {"grid","panels"} else None), anchors, ev


def render(run, cfg, digest, preflight, opts, dest, workers, dry):
    batch = Batch(run, cfg, digest, preflight, workers)
    install = cfg.get("runtime", {}).get("ricepilaf_dir") if cfg["models"].get("ricepilaf", True) else None
    aliases = load_ricepilaf_id_aliases(install)
    atlas = Atlas(opts, batch.samples, batch.groups, aliases, batch.chrom_map)
    if opts.marker_plan and not set(opts.plots) & {"stacking","panels"}:
        raise ValueError("A marker plan requires stacking or panels")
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
    qtls = selected_regions(batch.master, opts)
    markers = forest.markers(opts, qtls) if set(opts.plots) & {"forest", "panels"} else []
    paper = dest/"13_Publication_Panels"
    targets = {}
    if "panels" in opts.plots or opts.detail_genes:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"], batch.cfg.get("input", {}).get("ref_fasta", ""), batch.cfg.get("input", {}).get("chrom_map", ""))
        targets, genes = panels.detail_targets(panel, opts, markers, batch.cfg["input"]["ref_gff3"],
                                               batch.chrom_map)
    regions = shared_regions(qtls, atlas.family)
    draw = partial(draw_trait, batch=batch, atlas=atlas, dest=dest, regions=regions,
                   markers=list(dict.fromkeys([*markers, *targets])), targets=targets)
    count = min(workers, len(opts.traits))
    if count == 1:
        results = list(map(draw, opts.traits))
    else:
        with ProcessPoolExecutor(max_workers=count) as pool:
            results = list(pool.map(draw, opts.traits))
    if set(opts.plots) & {"grid","panels"}:
        grids([r[0] for r in results], batch, opts, dest)
    if "phenotype" in opts.plots and len(opts.traits) > 1:
        phenotype_grid(batch, atlas, dest)
    contents = [r[2] for r in results]
    if "catalog" in opts.plots:
        grids([ev.catalog for ev in contents], batch, opts, dest)
    if targets:
        panels.marker_panels(batch, atlas, panel, targets, genes, contents, paper/"Loci")
    estimates = [r for ev in contents for r in ev.forest if r["SNP"] in markers]
    if "forest" in opts.plots:
        forest.draw_forest(estimates, opts, dest/"12_Marginal_Forest")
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
    if set(opts.plots) & {"differentiation", "pyramiding", "tables", "panels"}:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"], batch.cfg.get("input", {}).get("ref_fasta", ""), batch.cfg.get("input", {}).get("chrom_map", ""))
        freq, top, scores = summarize_materials(batch, atlas, panel, qtls, known, candidates, dest/"08_Alleles", workers)
    if set(opts.plots) & {"stacking","panels"}:
        panel = load_panel(batch.prefix, len(batch.samples), batch.qc["n_snps_M"], batch.cfg.get("input", {}).get("ref_fasta", ""), batch.cfg.get("input", {}).get("chrom_map", ""))
        stacks = combinations(batch, atlas, panel, qtls, dest/"08_Alleles/Stacking", marker_groups)
    if "panels" in opts.plots:
        panels.phenotype_panels(batch, atlas, paper)
        panels.score_panels(scores, stacks, atlas, paper)
    if "audit" in opts.plots:
        compared = [r for ev in contents for r in ev.peaks if r["Model"] in opts.compare_models]
        audit(batch, opts, contents, compared, dest/"09_Audit")
    qc_rows = overview(batch, atlas)
    selection_book(dest, qc_rows, contents)
    if "tables" in opts.plots:
        folder = dest/"10_Supplement"
        supplement(batch, opts, qc_rows, known, candidates, effects, freq, top, folder, regions)
        ids = {r["Gene_ID"] for r in candidates}
        write_tsv(folder/"Gene_ID_Mapping.tsv", ["Gene_ID", "RicePilaf_Alias", "Catalog_Match", "Catalog_ID"],
                  atlas.mapping_rows(ids, aliases))
        print(f"Unique candidate IDs: {len(ids)}, RicePilaf alias available: {len(ids & aliases.keys())}", flush=True)
        (folder/"Methods_CN_EN.md").write_text(methods(batch, atlas, qc_rows), encoding="utf-8")
    if "supplement" in opts.plots:
        collect(batch, opts.traits, dest/"10_Supplement/Source_Figures")
    index(batch, atlas, qc_rows, dest)
    print(f"Stage 15 completed in {dest}", flush=True)
