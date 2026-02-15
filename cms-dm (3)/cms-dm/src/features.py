"""
Common feature space for SM (CMS Open Data NanoAOD) and DM benchmark (MC).
Event-level and kinematic observables only; no generator-level or truth at inference.
"""

from __future__ import annotations

from typing import Any

import numpy as np

# Feature names that must exist (or be derived) in both SM and DM data.
EVENT_LEVEL_FEATURES = [
    "nMuon",
    "nElectron",
    "nJet",
    "MET_pt",
    "MET_phi",
    "MET_sumEt",
]

KINEMATIC_FEATURES = [
    "Muon_pt_0",
    "Muon_eta_0",
    "Muon_phi_0",
    "Jet_pt_0",
    "Jet_eta_0",
    "Jet_phi_0",
    "Jet_pt_1",
    "Jet_eta_1",
    "Jet_phi_1",
]

ALL_FEATURES = EVENT_LEVEL_FEATURES + KINEMATIC_FEATURES

# Extended set: 50 features for anomaly/closure analysis (see config/features_50.yaml).
EXTENDED_FEATURES_50 = [
    "nMuon",
    "nElectron",
    "nJet",
    "MET_pt",
    "MET_phi",
    "MET_sumEt",
    "Muon_pt_0",
    "Muon_eta_0",
    "Muon_phi_0",
    "Muon_pt_1",
    "Muon_eta_1",
    "Muon_phi_1",
    "Electron_pt_0",
    "Electron_eta_0",
    "Electron_phi_0",
    "Electron_pt_1",
    "Electron_eta_1",
    "Electron_phi_1",
    "Jet_pt_0",
    "Jet_eta_0",
    "Jet_phi_0",
    "Jet_pt_1",
    "Jet_eta_1",
    "Jet_phi_1",
    "Jet_pt_2",
    "Jet_eta_2",
    "Jet_phi_2",
    "Jet_pt_3",
    "Jet_eta_3",
    "Jet_phi_3",
    "HT",
    "ST",
    "M_ll",
    "M_jj_01",
    "M_jj_12",
    "delta_phi_MET_j0",
    "delta_phi_MET_j1",
    "min_delta_phi_MET_jets",
    "delta_R_j0_j1",
    "delta_phi_ll",
    "delta_R_ll",
    "Jet_btagDeepB_0",
    "Jet_btagDeepB_1",
    "MT_lep_MET",
    "HT_ratio",
    "MET_pt_HT_ratio",
    "nJet_pt30",
    "Jet_mass_0",
    "LeadLepton_pt",
    "sum_pt_leptons",
]


def _pad_or_lead(arr: np.ndarray, index: int, fill: float = 0.0) -> np.ndarray:
    """First element per event, or fill if not enough entries."""
    if arr.ndim == 1:
        return np.where(np.ones_like(arr, dtype=bool), fill, fill)  # scalar per event
    n_events = len(arr)
    out = np.full(n_events, fill, dtype=np.float32)
    for i in range(n_events):
        row = arr[i]
        if isinstance(row, (list, np.ndarray)) and len(row) > index:
            out[i] = float(row[index])
        elif hasattr(row, "__len__") and len(row) > index:
            out[i] = float(row[index])
    return out


def _safe_count(arr: Any) -> np.ndarray:
    """Per-event count (length of each row)."""
    if arr.ndim == 1:
        return np.ones(len(arr), dtype=np.int32)  # scalar
    return np.array([len(row) for row in arr], dtype=np.int32)


def build_features_from_nanoaod(
    Muon_pt: np.ndarray,
    Muon_eta: np.ndarray,
    Muon_phi: np.ndarray,
    Electron_pt: np.ndarray,
    Jet_pt: np.ndarray,
    Jet_eta: np.ndarray,
    Jet_phi: np.ndarray,
    MET_pt: np.ndarray,
    MET_phi: np.ndarray,
    MET_sumEt: np.ndarray,
) -> dict[str, np.ndarray]:
    """
    Build common feature dict from NanoAOD-like arrays (jagged or flat).
    All arrays are per-event: either 1d (same length) or 2d (jagged).
    """
    n_events = len(MET_pt)
    nMuon = _safe_count(Muon_pt) if Muon_pt.ndim > 1 else np.ones(n_events, dtype=np.int32)
    nElectron = _safe_count(Electron_pt) if Electron_pt.ndim > 1 else np.ones(n_events, dtype=np.int32)
    nJet = _safe_count(Jet_pt) if Jet_pt.ndim > 1 else np.ones(n_events, dtype=np.int32)

    def lead0(x: np.ndarray, fill: float = 0.0) -> np.ndarray:
        if x.ndim == 1:
            return x
        out = np.full(n_events, fill, dtype=np.float32)
        for i in range(n_events):
            if len(x[i]) > 0:
                out[i] = float(x[i][0])
        return out

    def lead1(x: np.ndarray, fill: float = 0.0) -> np.ndarray:
        if x.ndim == 1:
            return np.full(n_events, fill, dtype=np.float32)
        out = np.full(n_events, fill, dtype=np.float32)
        for i in range(n_events):
            if len(x[i]) > 1:
                out[i] = float(x[i][1])
        return out

    return {
        "nMuon": nMuon.astype(np.float32),
        "nElectron": nElectron.astype(np.float32),
        "nJet": nJet.astype(np.float32),
        "MET_pt": np.asarray(MET_pt, dtype=np.float32).flatten()[:n_events],
        "MET_phi": np.asarray(MET_phi, dtype=np.float32).flatten()[:n_events],
        "MET_sumEt": np.asarray(MET_sumEt, dtype=np.float32).flatten()[:n_events],
        "Muon_pt_0": lead0(Muon_pt),
        "Muon_eta_0": lead0(Muon_eta),
        "Muon_phi_0": lead0(Muon_phi),
        "Jet_pt_0": lead0(Jet_pt),
        "Jet_eta_0": lead0(Jet_eta),
        "Jet_phi_0": lead0(Jet_phi),
        "Jet_pt_1": lead1(Jet_pt),
        "Jet_eta_1": lead1(Jet_eta),
        "Jet_phi_1": lead1(Jet_phi),
    }


def get_feature_array(features: dict[str, np.ndarray], names: list[str] | None = None) -> np.ndarray:
    """Stack features into (n_events, n_features) array."""
    names = names or ALL_FEATURES
    return np.column_stack([features[n] for n in names])
