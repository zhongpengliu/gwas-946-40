"""Dynamic rice reference chromosome lengths, gene ID normalization, and RicePilaf ID bridging."""
from __future__ import annotations

import pickle
import re
from pathlib import Path

# Nipponbare IRGSP-1.0 / MSU7 12 nuclear chromosome lengths (bp)
NIPPONBARE_LENGTHS: dict[int, int] = {
    1: 43270923, 2: 35937250, 3: 36413819, 4: 35502694,
    5: 29958434, 6: 31248787, 7: 29697621, 8: 28443022,
    9: 23012720, 10: 23207287, 11: 29021106, 12: 27531856,
}

MSU_GENE_RE = re.compile(r"^LOC_Os(\d{2})g(\d{5,7})(?:\.\d+)?$", re.IGNORECASE)
RAP_GENE_RE = re.compile(r"^Os(\d{2})g(\d{7})(?:-\d+|\.\d+)?$", re.IGNORECASE)


def parse_rice_chrom(raw: str | int, chrom_map: dict[str, int] | None = None) -> int | None:
    s = str(raw or "").strip()
    if not s:
        return None
    if chrom_map and s in chrom_map:
        c = chrom_map[s]
        return c if 1 <= c <= 12 else None
    m = re.fullmatch(r"(?:chr|chromosome)?0*([1-9]|1[0-2])(?:\.0+)?", s, re.IGNORECASE)
    return int(m.group(1)) if m else None


def read_chrom_map(chrom_map_path: str | Path | None) -> dict[str, int]:
    """Map one declared native name per chromosome. Missing archives may use standard names."""
    if not chrom_map_path or not Path(chrom_map_path).is_file():
        return {}
    mapping = {}
    with Path(chrom_map_path).open(encoding="utf-8") as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip():
                continue
            fields = line.split()
            if (len(fields) != 2 or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", fields[0])
                    or not re.fullmatch(r"[1-9]|1[0-2]", fields[1])):
                raise ValueError(f"Invalid chrom_map row {n}: {line.strip()}")
            name, number = fields[0], int(fields[1])
            if name in mapping or number in mapping.values() or parse_rice_chrom(name) not in (None, number):
                raise ValueError(f"Ambiguous chrom_map row {n}: {line.strip()}")
            mapping[name] = number
    return mapping


def indexed_chromosomes(names, chrom_map=None):
    """Use exactly one literal contig for each nuclear chromosome within each input."""
    by_number = {}
    for name in names:
        c = parse_rice_chrom(name, chrom_map)
        if c is None:
            continue
        if c in by_number:
            raise ValueError(f"Duplicate chromosome {c}: {by_number[c]} and {name}")
        by_number[c] = name
    return by_number


def raw_vcf_chromosomes(path, chrom_map):
    """Freeze actual indexed VCF contigs independently of FASTA and GFF3 spelling."""
    import pysam
    index = str(path) + (".csi" if Path(str(path) + ".csi").is_file() else ".tbi")
    with pysam.TabixFile(str(path), index=index) as vcf:
        names = indexed_chromosomes(vcf.contigs, chrom_map)
    require_nuclear_chromosomes(names)
    return names


def vcf_chrom(cfg, chrom, kind="clean"):
    """Translate numerical BIM coordinates to the literal name in clean or depth VCF."""
    number = parse_rice_chrom(chrom)
    if number is None:
        raise ValueError(f"Invalid rice chromosome {chrom}")
    names = cfg.get("panel_contigs", {}).get(kind)
    if names is None:  # Archive or standalone script using a pre-4.9.1 configuration.
        return f"Chr{number}"
    name = names.get(number, names.get(str(number)))
    if not name:
        raise ValueError(f"Chromosome {number} absent from {kind} VCF")
    return name


def _sequences(fasta):
    name, size = None, 0
    with fasta.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if name is not None:
                    yield name, size
                fields = line[1:].split()
                if not fields or line[1:2].isspace():
                    raise ValueError(f"Empty FASTA identifier in {fasta}")
                name, size = fields[0].decode(), 0
            elif name is None and line.strip():
                raise ValueError(f"Expected FASTA header in {fasta}")
            else:
                size += len(line.strip())
    if name is not None:
        yield name, size


def _index_rows(index):
    with index.open() as stream:
        for n, line in enumerate(stream, 1):
            fields = line.split()
            if len(fields) < 2 or not fields[1].isdigit():
                raise ValueError(f"Malformed FASTA index {index}:{n}")
            yield fields[0], int(fields[1])


def _lengths(rows):
    result = {}
    for name, size in rows:
        if size < 1 or name in result:
            raise ValueError(f"Invalid length or duplicate FASTA record: {name}")
        result[name] = size
    if not result:
        raise ValueError("No sequences in FASTA or FASTA index")
    return result


def read_fasta_sizes(fasta_path, *, verify=False):
    """Read indexed lengths, optionally verifying every name and length against the FASTA."""
    if not fasta_path or not Path(fasta_path).is_file():
        return {}
    fp = Path(fasta_path)
    fai = Path(str(fp) + ".fai")
    if fai.is_file():
        sizes = _lengths(_index_rows(fai))
        if verify and sizes != _lengths(_sequences(fp)):
            raise ValueError(f"FASTA and its index disagree: {fp}")
    else:
        sizes = _lengths(_sequences(fp))
    return sizes


def read_fasta_chrom_lengths(fasta_path, chrom_map_path=None, *, verify=False):
    sizes = read_fasta_sizes(fasta_path, verify=verify)
    names = indexed_chromosomes(sizes, read_chrom_map(chrom_map_path))
    return {c: sizes[name] for c, name in names.items()}


def require_nuclear_chromosomes(lengths):
    missing = sorted(set(NIPPONBARE_LENGTHS) - set(lengths))
    if missing:
        raise ValueError(f"Incomplete reference FASTA or chrom_map. Missing chromosomes: {missing}")


def is_nipponbare_coordinate_system(lengths: dict[int, int]) -> tuple[bool, str]:
    """A necessary length check for RicePilaf, not proof of sequence identity."""
    mismatches = [f"Chr{c}:obs={lengths.get(c)},nb={exp}" for c, exp in NIPPONBARE_LENGTHS.items()
                  if lengths.get(c) != exp]
    if mismatches:
        return False, "; ".join(mismatches[:4])
    return True, "nipponbare_irgsp1_msu7"


def canonical_gene_id(raw: str) -> str:
    """Normalize GFF3 / SnpEff / catalog gene identifiers across MSU7, RAP-DB, and custom rice assemblies."""
    s = str(raw or "").strip()
    if not s:
        return ""
    for prefix in ("gene:", "transcript:", "mRNA:", "CDS:"):
        if s.lower().startswith(prefix.lower()):
            s = s[len(prefix):].strip()
    m_msu = MSU_GENE_RE.match(s)
    if m_msu:
        return f"LOC_Os{m_msu.group(1)}g{m_msu.group(2)}"
    m_rap = RAP_GENE_RE.match(s)
    if m_rap:
        return f"Os{m_rap.group(1)}g{m_rap.group(2)}"
    # Strip trailing transcript isoform suffix like .t1 or .1 only if base has >=6 chars with letters+digits
    m_iso = re.match(r"^([A-Za-z][A-Za-z0-9_-]{4,}[0-9])\.(?:t?\d+)$", s)
    if m_iso:
        return m_iso.group(1)
    return s


class _MappingReader(pickle.Unpickler):
    """The RicePilaf mapping is a dictionary of strings. Never import objects from an archive."""
    def find_class(self, module, name):
        raise ValueError("Expected a plain RicePilaf gene ID mapping")


def load_ricepilaf_id_aliases(ricepilaf_dir: str | Path | None) -> dict[str, str]:
    """Use only unambiguous MSU7 <-> RAP-DB pairs. Never select the first of multiple hits."""
    if not ricepilaf_dir:
        return {}
    pkl = Path(ricepilaf_dir) / "static/app_data/gene_id_mapping/iric_mapping/msu_to_iric.pickle"
    if not pkl.is_file():
        return {}
    try:
        with pkl.open("rb") as fh:
            mapping = _MappingReader(fh).load()
    except (pickle.UnpicklingError, EOFError) as exc:
        raise ValueError(f"Broken RicePilaf gene ID mapping: {pkl}") from exc
    if not isinstance(mapping, dict):
        raise ValueError(f"Invalid RicePilaf gene ID mapping: {pkl}")
    pairs = {}
    for raw_msu, raw_rap in mapping.items():
        if (not isinstance(raw_msu, str) or not isinstance(raw_rap, str)
                or not MSU_GENE_RE.fullmatch(raw_msu) or not RAP_GENE_RE.fullmatch(raw_rap)):
            raise ValueError(f"Invalid MSU7/RAP pair in {pkl}")
        msu, rap = canonical_gene_id(raw_msu), canonical_gene_id(raw_rap)
        pairs.setdefault(msu, set()).add(rap)
        pairs.setdefault(rap, set()).add(msu)
    return {key: other for key, values in pairs.items() if len(values) == 1
            for other in values if len(pairs[other]) == 1}


_SUBSPECIES_ALIASES = {
    "indica": "Indica", "ind": "Indica", "xi": "Indica", "xian": "Indica", "籼": "Indica", "籼稻": "Indica",
    "japonica": "Japonica", "jap": "Japonica", "gj": "Japonica", "geng": "Japonica", "粳": "Japonica", "粳稻": "Japonica",
    "aus": "Aus", "aro": "Aromatic", "aromatic": "Aromatic", "basmati": "Basmati",
    "intermediate": "Intermediate", "admixed": "Admixed", "admix": "Admixed",
}


def normalize_subspecies(raw: str) -> str:
    """Normalize common rice subspecies codes (XI/GJ/Ind/Jap/籼/粳) while preserving custom cohort group names."""
    s = str(raw or "").strip()
    if not s:
        return ""
    if s.lower() in {"unknown", "unassigned", "na", "n/a", "nan", "-", "."}:
        return ""
    return _SUBSPECIES_ALIASES.get(s.lower(), s)
