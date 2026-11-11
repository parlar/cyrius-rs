"""Analysis of the zone-noise experiment (plan: docs/superpowers/plans/2026-11-11-zone-noise.md).

This module reads the per-sample name sets written by `cyrius-rs/examples/noise_counts.rs` (plan E0) and,
in later build steps, applies thinning, cell votes and the statistics of the plan to them.
Importing it has no side effects.
"""
import gzip
import json

NAMES_FORMAT = "zone-noise-names-v1"
N_SITES = 117


def load_names(path) -> dict:
    """Load a `noise_counts` names file (gzip-compressed JSON).

    Returns {"sample": str, "contig": str, "d6": [set of names] * 117, "d7": [set of names] * 117}.
    Raises ValueError if the format tag, `n_sites` or the length of either list is not as written by E0.
    """
    with gzip.open(path, "rb") as fh:
        obj = json.loads(fh.read())
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: not a JSON object")
    if obj.get("format") != NAMES_FORMAT:
        raise ValueError(f"{path}: format {obj.get('format')!r}, expected {NAMES_FORMAT!r}")
    if obj.get("n_sites") != N_SITES:
        raise ValueError(f"{path}: n_sites {obj.get('n_sites')!r}, expected {N_SITES}")
    for key in ("d6", "d7"):
        lists = obj.get(key)
        if not isinstance(lists, list) or len(lists) != N_SITES:
            n = len(lists) if isinstance(lists, list) else None
            raise ValueError(f"{path}: {key} has {n} site lists, expected {N_SITES}")
    return {
        "sample": obj["sample"],
        "contig": obj["contig"],
        "d6": [set(names) for names in obj["d6"]],
        "d7": [set(names) for names in obj["d7"]],
    }
