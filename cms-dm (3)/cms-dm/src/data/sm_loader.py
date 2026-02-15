"""
Load CMS Open Data Run-2016 NanoAOD (SingleMuon / MuonEG) from Docker or local path.
SM data only; no labels. Used as reference to train density model.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterator

import numpy as np

try:
    import uproot
except ImportError:
    uproot = None

from ..features import ALL_FEATURES, build_features_from_nanoaod, get_feature_array


def _ensure_uproot() -> None:
    if uproot is None:
        raise ImportError("uproot is required for SM NanoAOD. Install with: pip install uproot")


def load_sm_nanoaod_chunk(
    path: str | Path,
    tree_name: str = "Events",
    branches: list[str] | None = None,
    max_events: int | None = None,
) -> dict[str, np.ndarray]:
    """
    Load one ROOT file (NanoAOD) and return arrays needed for feature building.
    path: path to .root file (e.g. inside Docker mount or local).
    """
    _ensure_uproot()
    path = Path(path)
    if not path.suffix.lower() == ".root":
        raise ValueError("Expected a .root file")
    needed = {
        "Muon_pt", "Muon_eta", "Muon_phi",
        "Electron_pt",
        "Jet_pt", "Jet_eta", "Jet_phi",
        "MET_pt", "MET_phi", "MET_sumEt",
    }
    with uproot.open(path) as f:
        tree = f[tree_name]
        if branches:
            to_read = list(set(needed) & set(tree.keys()) | set(branches))
        else:
            to_read = [b for b in needed if b in tree.keys()]
        if "MET_sumEt" not in tree.keys():
            to_read = [b for b in to_read if b != "MET_sumEt"]
        arrays = tree.arrays(to_read, library="np", entry_stop=max_events)

    # Normalise to numpy; uproot returns jagged as object arrays or awkward
    out = {}
    for k, v in arrays.items():
        if hasattr(v, "to_numpy"):
            out[k] = v.to_numpy()
        elif hasattr(v, "to_list"):
            out[k] = np.array(v.to_list(), dtype=object)
        else:
            out[k] = np.asarray(v)

    n_events = len(out["MET_pt"]) if "MET_pt" in out else 0
    if "MET_sumEt" not in out and n_events:
        out["MET_sumEt"] = np.zeros(n_events, dtype=np.float32)

    return out


def build_sm_features_from_arrays(arrays: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Build common feature dict from raw NanoAOD arrays (from load_sm_nanoaod_chunk)."""
    return build_features_from_nanoaod(
        Muon_pt=arrays["Muon_pt"],
        Muon_eta=arrays["Muon_eta"],
        Muon_phi=arrays["Muon_phi"],
        Electron_pt=arrays["Electron_pt"],
        Jet_pt=arrays["Jet_pt"],
        Jet_eta=arrays["Jet_eta"],
        Jet_phi=arrays["Jet_phi"],
        MET_pt=arrays["MET_pt"],
        MET_phi=arrays["MET_phi"],
        MET_sumEt=arrays["MET_sumEt"],
    )


def load_sm_features(
    paths: list[str] | list[Path],
    tree_name: str = "Events",
    max_events_per_file: int | None = None,
    max_total_events: int | None = None,
) -> np.ndarray:
    """
    Load multiple ROOT files and return (n_events, n_features) array.
    Stops after max_total_events if set.
    """
    all_feats = []
    total = 0
    for p in paths:
        if max_total_events is not None and total >= max_total_events:
            break
        n_this = max_events_per_file
        if max_total_events is not None:
            n_this = min(n_this or max_total_events, max_total_events - total)
        raw = load_sm_nanoaod_chunk(p, tree_name=tree_name, max_events=n_this)
        feats = build_sm_features_from_arrays(raw)
        X = get_feature_array(feats, ALL_FEATURES)
        all_feats.append(X)
        total += len(X)
    return np.vstack(all_feats) if all_feats else np.empty((0, len(ALL_FEATURES)))


def iterate_sm_root_files(
    base_path: str | Path,
    datasets: list[str],
    extension: str = ".root",
) -> Iterator[Path]:
    """Yield .root files under base_path/dataset/..."""
    base = Path(base_path)
    for ds in datasets:
        d = base / ds
        if not d.exists():
            continue
        for f in d.rglob(f"*{extension}"):
            if f.is_file():
                yield f
