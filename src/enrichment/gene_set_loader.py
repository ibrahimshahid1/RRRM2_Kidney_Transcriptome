# src/enrichment/gene_set_loader.py
"""Load Enrichr, .gmt, and curated-YAML gene sets, resolving symbols via the Ensembl id_map."""
from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import sys
import tempfile

import yaml

from src.common import REPO_ROOT

logger = logging.getLogger(__name__)

DEFAULT_CACHE = REPO_ROOT / "data" / "processed" / "gene_sets"
DEFAULT_CURATED_YAML = REPO_ROOT / "config" / "gene_sets.yaml"
DEFAULT_ID_MAP = REPO_ROOT / "data" / "processed" / "resources" / "id_map.json"
DEFAULT_SEGMENT_MARKERS = REPO_ROOT / "data" / "processed" / "segment_markers"

# Enrichr is fetched over HTTPS only. gseapy 1.1.1 hardcodes http://maayanlab.cloud,
# which an HTTPS-only egress proxy refuses, so the direct request below is primary
# and gseapy is only a fallback.
ENRICHR_URL = "https://maayanlab.cloud/Enrichr"
ENRICHR_TIMEOUT_S = 60.0

# Default Enrichr libraries (mouse-specific first)
DEFAULT_LIBRARIES: list[str] = [
    "KEGG_2019_Mouse",
    "WikiPathways_2024_Mouse",
    "Reactome_2022",
    "MSigDB_Hallmark_2020",
]


# Ensembl-backed symbol resolution

def load_id_map(path: Path | None = None) -> dict[str, str]:
    """Load the Ensembl->Symbol map as a lowercase-symbol to canonical-mouse-symbol lookup."""
    if path is None:
        path = DEFAULT_ID_MAP

    lookup: dict[str, str] = {}

    if not path.exists():
        print(f"  WARNING: id_map not found at {path}")
        print("  Run `python -m legacy.workflow_a_network_rewiring.idmap.build_id_map` first.")
        print("  Symbol resolution will fall back to raw strings.")
        return lookup

    with open(path) as f:
        raw = json.load(f)  # {ensembl_id: symbol}

    # Build case-insensitive symbol → canonical symbol
    for _ens_id, sym in raw.items():
        if sym:
            lookup[sym.lower()] = sym
            # Also map the Ensembl ID itself
            lookup[_ens_id.lower()] = sym

    return lookup


def resolve_symbol(sym: str, lookup: dict[str, str]) -> str:
    """Resolve a gene symbol to canonical mouse form via the id_map, falling back to the input."""
    canonical = lookup.get(sym.lower())
    if canonical:
        return canonical
    return sym


# Curated sets from YAML

def load_curated_from_yaml(
    yaml_path: Path | None = None,
    id_map_path: Path | None = None,
) -> dict[str, list[str]]:
    """Load curated gene sets from config/gene_sets.yaml, resolving symbols via the id_map."""
    if yaml_path is None:
        yaml_path = DEFAULT_CURATED_YAML
    if id_map_path is None:
        id_map_path = DEFAULT_ID_MAP

    if not yaml_path.exists():
        print(f"  WARNING: Curated gene sets YAML not found: {yaml_path}")
        return {}

    with open(yaml_path) as f:
        config = yaml.safe_load(f)

    lookup = load_id_map(id_map_path)

    sets: dict[str, list[str]] = {}
    skipped = []

    for key, val in config.items():
        # Skip non-gene-set entries (enrichment_databases, etc.)
        if not isinstance(val, dict) or "genes" not in val:
            continue

        genes_raw = val["genes"]
        if not isinstance(genes_raw, list):
            continue

        # Flatten: could be a flat list of strings, or a dict of sublists
        flat: list[str] = []
        for item in genes_raw:
            if isinstance(item, str):
                flat.append(item.strip())
            elif isinstance(item, list):
                flat.extend(s.strip() for s in item if isinstance(s, str))
            elif isinstance(item, dict):
                # nested subcategory like {kinases: [...]}
                for sublist in item.values():
                    if isinstance(sublist, list):
                        flat.extend(s.strip() for s in sublist if isinstance(s, str))

        # Resolve symbols
        resolved = []
        for sym in flat:
            canonical = resolve_symbol(sym, lookup)
            resolved.append(canonical)

        if resolved:
            sets[key] = resolved
        else:
            skipped.append(key)

    if skipped:
        print(f"  Skipped empty gene sets: {skipped}")

    n_resolved = sum(1 for s in sets.values() for g in s
                     if g.lower() in lookup)
    n_total = sum(len(s) for s in sets.values())
    if lookup:
        print(f"  Curated sets: {len(sets)} loaded, "
              f"{n_resolved}/{n_total} symbols resolved via Ensembl id_map")
    else:
        print(f"  Curated sets: {len(sets)} loaded (no id_map — using raw symbols)")

    return sets


# Data-driven segment marker panels

def load_segment_marker_panels(
    marker_dir: Path | None = None,
) -> dict[str, list[str]]:
    """Load Phase 1.5b per-segment marker panels as 'segment_markers::SEGMENT' gene sets."""
    import os

    sets: dict[str, list[str]] = {}
    dirs_to_check: list[Path] = []

    if marker_dir is not None:
        dirs_to_check.append(marker_dir)

    # Check current run's segment_markers dir
    results_dir = os.environ.get("RRRM_RESULTS_DIR")
    if results_dir:
        dirs_to_check.append(Path(results_dir) / "segment_markers")

    # Check default location
    dirs_to_check.append(DEFAULT_SEGMENT_MARKERS)

    found_dir = None
    for d in dirs_to_check:
        if d.exists() and list(d.glob("*_marker_panel.txt")):
            found_dir = d
            break

    if found_dir is None:
        return sets

    for panel_file in sorted(found_dir.glob("*_marker_panel.txt")):
        segment = panel_file.stem.replace("_marker_panel", "")
        genes = [g.strip() for g in panel_file.read_text().strip().split("\n")
                 if g.strip()]
        if genes:
            sets[segment] = genes

    return sets


# Enrichr fetcher

class GeneSetFetchError(RuntimeError):
    """An Enrichr library could not be obtained (or was empty).

    An empty gene-set library silently turns an enrichment analysis into "nothing
    is enriched", so a failed fetch is an error, never an empty result.
    """


def parse_enrichr_text(text: str) -> dict[str, list[str]]:
    """Parse Enrichr ``mode=text`` output into ``{term: [gene, ...]}``.

    Each line is ``term<TAB>description<TAB>gene<TAB>gene...``. Weighted libraries
    write ``GENE,weight``; the weight is dropped, matching ``gseapy.get_library``.
    Blank lines and terms with no genes are skipped; gene order and any duplicate
    genes are kept as published.
    """
    library: dict[str, list[str]] = {}
    for line in text.splitlines():
        fields = line.strip().split("\t")
        term = fields[0].strip()
        if not term:
            continue
        genes = [g.split(",")[0] for g in fields[2:]]
        genes = [g for g in genes if g]
        if genes:
            library[term] = genes
    return library


def _fetch_enrichr_https(name: str, timeout: float) -> dict[str, list[str]]:
    """Fetch a library with ``requests`` over HTTPS (honours HTTPS_PROXY and the CA env)."""
    import requests

    response = requests.get(
        f"{ENRICHR_URL}/geneSetLibrary",
        params={"mode": "text", "libraryName": name},
        timeout=timeout,
    )
    response.raise_for_status()
    return parse_enrichr_text(response.content.decode("utf-8"))


def _fetch_enrichr_gseapy(name: str, timeout: float) -> dict[str, list[str]]:
    """Fallback: ``gseapy.get_library`` (plain HTTP in gseapy 1.1.1; fails behind an HTTPS-only proxy)."""
    import gseapy as gp

    return gp.get_library(name=name)


def _read_library_cache(cache_file: Path) -> dict[str, list[str]] | None:
    """Return the cached library, or None when the cache is absent or unusable.

    An empty or unreadable cache is reported loudly and ignored (never returned),
    so a poisoned ``{}`` file from an earlier failed run cannot mask a real fetch.
    """
    if not cache_file.exists():
        return None
    try:
        with open(cache_file) as handle:
            cached = json.load(handle)
    except (OSError, ValueError) as exc:
        logger.error("Ignoring unreadable gene-set cache %s: %s", cache_file, exc)
        return None
    if not isinstance(cached, dict) or not any(cached.values()):
        logger.error("Ignoring empty gene-set cache %s; re-fetching from Enrichr", cache_file)
        return None
    return cached


def _write_library_cache(cache_file: Path, library: dict[str, list[str]]) -> None:
    """Write the cache atomically, so an interrupted run never leaves a partial file."""
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=cache_file.parent, prefix=cache_file.name, suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(library, handle, indent=1)
        os.replace(tmp_name, cache_file)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def fetch_enrichr_library(
    name: str,
    cache_dir: Path,
    *,
    strict: bool = True,
    timeout: float = ENRICHR_TIMEOUT_S,
) -> dict[str, list[str]]:
    """Fetch an Enrichr gene-set library; cache as JSON for offline reuse.

    Order: a non-empty cache file, then a direct HTTPS request, then gseapy. A
    library is cached only when it is non-empty. When every source fails the error
    is logged and, with ``strict`` (the default), ``GeneSetFetchError`` is raised;
    ``strict=False`` returns ``{}`` after the error log and never writes a cache.
    """
    cache_file = Path(cache_dir) / f"{name}.json"

    cached = _read_library_cache(cache_file)
    if cached is not None:
        print(f"  Loading from cache: {cache_file.name}")
        return cached

    failures: list[str] = []
    for label, fetch in (("https", _fetch_enrichr_https), ("gseapy", _fetch_enrichr_gseapy)):
        try:
            library = fetch(name, timeout)
        except ImportError as exc:
            failures.append(f"{label}: {exc} (pip install {exc.name or label})")
            continue
        except Exception as exc:  # network, TLS, proxy refusal, HTTP status, parse
            failures.append(f"{label}: {type(exc).__name__}: {exc}")
            continue
        if not library or not any(library.values()):
            failures.append(f"{label}: returned an empty library")
            continue
        _write_library_cache(cache_file, library)
        print(f"  Fetched via {label} and cached: {len(library)} gene sets")
        return library

    message = (
        f"Could not fetch Enrichr library {name!r}; refusing to continue with an "
        f"empty library and nothing was cached. Attempts: " + " | ".join(failures)
    )
    logger.error(message)
    if strict:
        raise GeneSetFetchError(message)
    return {}


def list_enrichr_libraries(timeout: float = ENRICHR_TIMEOUT_S) -> list[str]:
    """Names of the active Enrichr libraries (HTTPS first, gseapy as fallback)."""
    failures: list[str] = []
    try:
        import requests

        response = requests.get(f"{ENRICHR_URL}/datasetStatistics", timeout=timeout)
        response.raise_for_status()
        names = [row["libraryName"] for row in response.json()["statistics"]]
        if names:
            return sorted(names)
        failures.append("https: empty library list")
    except Exception as exc:
        failures.append(f"https: {type(exc).__name__}: {exc}")
    try:
        import gseapy as gp

        return sorted(gp.get_library_name())
    except Exception as exc:
        failures.append(f"gseapy: {type(exc).__name__}: {exc}")
    message = "Could not list Enrichr libraries. Attempts: " + " | ".join(failures)
    logger.error(message)
    raise GeneSetFetchError(message)


# GMT file loader

def load_gmt(path: Path) -> dict[str, list[str]]:
    """Parse a standard .gmt file (MSigDB / GSEA format)."""
    gene_sets: dict[str, list[str]] = {}
    with open(path) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            name = parts[0]
            genes = [g.strip() for g in parts[2:] if g.strip()]
            if genes:
                gene_sets[name] = genes
    return gene_sets


# Main entry point

def load_gene_sets(
    libraries: list[str] | None = None,
    gmt_files: list[str | Path] | None = None,
    cache_dir: Path | None = None,
    id_map_path: Path | None = None,
    curated_yaml: Path | None = None,
    min_size: int = 5,
    max_size: int = 500,
    include_curated: bool = True,
    include_segment_markers: bool = True,
    segment_marker_dir: Path | None = None,
    strict: bool = True,
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """Load size-filtered Enrichr/.gmt/YAML gene sets; returns (gene_sets, set_to_library).

    ``strict`` (default) raises ``GeneSetFetchError`` when a requested Enrichr
    library cannot be obtained, instead of quietly analysing without it. With
    ``strict=False`` the library is skipped after an error log and the failed
    names are re-listed in a final error line.
    """
    if cache_dir is None:
        cache_dir = DEFAULT_CACHE
    cache_dir.mkdir(parents=True, exist_ok=True)

    if libraries is None:
        libraries = list(DEFAULT_LIBRARIES)

    # Load symbol resolver
    lookup = load_id_map(id_map_path)

    gene_sets: dict[str, list[str]] = {}
    set_to_library: dict[str, str] = {}

    # 1) Enrichr libraries
    failed_libraries: list[str] = []
    for lib_name in libraries:
        print(f"Gene set library: {lib_name}")
        raw = fetch_enrichr_library(lib_name, cache_dir, strict=strict)
        if not raw:
            failed_libraries.append(lib_name)
            continue

        # Resolve symbols via Ensembl id_map (no more title-casing hack)
        normed: dict[str, list[str]] = {}
        for k, v in raw.items():
            normed[k] = [resolve_symbol(s, lookup) for s in v]

        n_kept = 0
        for set_name, genes in normed.items():
            if min_size <= len(genes) <= max_size:
                key = f"{lib_name}::{set_name}"
                gene_sets[key] = genes
                set_to_library[key] = lib_name
                n_kept += 1

        print(f"  Kept {n_kept} / {len(normed)} sets (size {min_size}–{max_size})")

    # 2) .gmt files
    if gmt_files:
        for gmt_path in gmt_files:
            p = Path(gmt_path)
            if not p.exists():
                print(f"  WARNING: GMT not found: {p}")
                continue
            raw = load_gmt(p)
            lib_name = p.stem
            n_kept = 0
            for set_name, genes in raw.items():
                genes = [resolve_symbol(s, lookup) for s in genes]
                if min_size <= len(genes) <= max_size:
                    key = f"{lib_name}::{set_name}"
                    gene_sets[key] = genes
                    set_to_library[key] = lib_name
                    n_kept += 1
            print(f"Gene set library: {lib_name} — {n_kept} / {len(raw)} sets from .gmt")

    # 3) Curated sets from YAML
    if include_curated:
        curated = load_curated_from_yaml(curated_yaml, id_map_path)
        n_cur = 0
        for set_name, genes in curated.items():
            key = f"curated::{set_name}"
            if min_size <= len(genes) <= max_size:
                gene_sets[key] = genes
                set_to_library[key] = "curated"
                n_cur += 1
        print(f"Gene set library: curated — {n_cur} sets from YAML")

    # 4) Data-driven segment marker panels
    if include_segment_markers:
        panels = load_segment_marker_panels(segment_marker_dir)
        n_seg = 0
        for seg_name, genes in panels.items():
            key = f"segment_markers::{seg_name}"
            if min_size <= len(genes) <= max_size:
                gene_sets[key] = genes
                set_to_library[key] = "segment_markers"
                n_seg += 1
        if panels:
            print(f"Gene set library: segment_markers — {n_seg} data-driven panels")

    if failed_libraries:
        logger.error(
            "Enrichr libraries NOT loaded (results exclude them): %s",
            ", ".join(failed_libraries),
        )

    print(f"\nTotal gene sets loaded: {len(gene_sets)}")
    return gene_sets, set_to_library


# CLI: list available Enrichr libraries
if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description="List or fetch Enrichr gene set libraries")
    ap.add_argument("--list", action="store_true", help="List available Enrichr libraries")
    ap.add_argument("--fetch", nargs="*", default=None,
                    help="Fetch and cache these libraries (default: DEFAULT_LIBRARIES)")
    ap.add_argument("--cache", default=str(DEFAULT_CACHE))
    args = ap.parse_args()

    try:
        if args.list:
            names = list_enrichr_libraries()
            mouse = [n for n in names if "mouse" in n.lower()]
            print(f"--- Mouse-specific ({len(mouse)}) ---")
            for n in sorted(mouse):
                print(f"  {n}")
            print(f"\n--- All ({len(names)}) ---")
            for n in sorted(names):
                print(f"  {n}")

        if args.fetch is not None:
            libs = args.fetch if args.fetch else DEFAULT_LIBRARIES
            load_gene_sets(libraries=libs, cache_dir=Path(args.cache))
    except GeneSetFetchError:
        # the cause was already logged at ERROR level by the fetcher
        print("ERROR: Enrichr fetch failed (details above); nothing was cached.",
              file=sys.stderr)
        sys.exit(1)
