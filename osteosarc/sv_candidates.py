"""637 candidate structural variants worth a closer look, with their evidence."""

import gzip
import json
from pathlib import Path


def load_sv_candidates(path=None):
    """Load the SV candidates (sv-candidates-v1); needs no network.

    Parameters
    ----------
    path : str or Path, optional
        Explicit path to a ``sv_candidates.json.gz`` or uncompressed
        ``sv_candidates.json`` file. When omitted, loads the packaged
        ``sv_candidates.json.gz`` (falling back to ``sv_candidates.json``).

    Returns
    -------
    dict
        ``targets`` maps nomination IDs to fixture-compatible targets, original
        calls, annotation, gene-expression and per-source RNA evidence.
        ``sources`` retains URLs and SHA-256 pins. Every call returns a new
        copy. Single breakends and unresolved geometries remain explicit
        ``kind='unresolved'`` targets, rather than disappearing.

    Notes
    -----
    Nominations include aliases and components of complex events. The
    ``adjacency_group_id`` groups identical retained-flank geometry, not alleles
    or independent mutations. Do not sum its RNA counts. T2 gene TPM is not
    mutant-transcript or protein abundance; incomplete assays remain missing.
    Protein hypotheses and ranking are produced by Isovar/Topiary, not inferred
    from membership in this catalogue.
    """
    if path is None:
        data_dir = Path(__file__).with_name("data")
        gz_path = data_dir / "sv_candidates.json.gz"
        path = gz_path if gz_path.exists() else data_dir / "sv_candidates.json"
    else:
        path = Path(path)
    raw = path.read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return json.loads(raw.decode("utf-8"))
