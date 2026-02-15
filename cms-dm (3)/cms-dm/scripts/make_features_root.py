"""
Create a compact ROOT file containing the 50-feature table (Features TTree).

Input: NanoAOD files streamed via XRootD (root://eospublic.cern.ch/...)
Output: ROOT file with a single tree "Features" and 50 branches.

This is a *feature-space* dataset for methodology / closure studies:
- No generator-level truth used at inference time
- Features are physically interpretable and derived from reconstructed objects
"""

import argparse
from pathlib import Path


def _declare_helpers():
    import ROOT  # type: ignore

    ROOT.gInterpreter.Declare(
        r"""
#include <algorithm>
#include <cmath>
#include <vector>

#include "ROOT/RVec.hxx"
#include "ROOT/RVecOps.hxx"
#include "Math/Vector4D.h"

using ROOT::VecOps::RVec;

inline float _dphi(float a, float b) {
  float d = std::fmod(a - b, 2.0f * float(M_PI));
  if (d > float(M_PI)) d -= 2.0f * float(M_PI);
  if (d <= -float(M_PI)) d += 2.0f * float(M_PI);
  return std::fabs(d);
}

inline float _dr(float eta1, float phi1, float eta2, float phi2) {
  const float deta = eta1 - eta2;
  const float dphi = _dphi(phi1, phi2);
  return std::sqrt(deta * deta + dphi * dphi);
}

inline float _safe_get(const RVec<float>& v, const RVec<int>& idx, int rank, float fill = 0.f) {
  if (rank < 0) return fill;
  if (idx.size() <= (size_t)rank) return fill;
  const int i = idx[rank];
  if (i < 0 || (size_t)i >= v.size()) return fill;
  return v[i];
}

inline float _safe_get_int_as_float(const RVec<int>& v, const RVec<int>& idx, int rank, float fill = 0.f) {
  if (rank < 0) return fill;
  if (idx.size() <= (size_t)rank) return fill;
  const int i = idx[rank];
  if (i < 0 || (size_t)i >= v.size()) return fill;
  return float(v[i]);
}

inline RVec<int> _argsort_desc(const RVec<float>& v) {
  auto idx = ROOT::VecOps::Argsort(v);
  std::reverse(idx.begin(), idx.end());
  return idx;
}

// Returns: [LeadLepton_pt, sum_pt_leptons, delta_phi_ll, delta_R_ll, M_ll, MT_lep_MET]
inline RVec<float> _lepton_pair_vars(
    const RVec<float>& Muon_pt, const RVec<float>& Muon_eta, const RVec<float>& Muon_phi,
    const RVec<float>& Electron_pt, const RVec<float>& Electron_eta, const RVec<float>& Electron_phi,
    float MET_pt, float MET_phi
) {
  struct Lep { float pt, eta, phi, m; };
  std::vector<Lep> leps;
  leps.reserve(Muon_pt.size() + Electron_pt.size());
  for (size_t i = 0; i < Muon_pt.size(); ++i) leps.push_back({Muon_pt[i], Muon_eta[i], Muon_phi[i], 0.105658f});
  for (size_t i = 0; i < Electron_pt.size(); ++i) leps.push_back({Electron_pt[i], Electron_eta[i], Electron_phi[i], 0.000511f});

  std::sort(leps.begin(), leps.end(), [](const Lep& a, const Lep& b){ return a.pt > b.pt; });

  float lead_pt = 0.f;
  float sum_pt = 0.f;
  float dphi_ll = 0.f;
  float dr_ll = 0.f;
  float mll = 0.f;
  float mt = 0.f;

  if (!leps.empty()) {
    lead_pt = leps[0].pt;
    sum_pt += leps[0].pt;
    mt = std::sqrt(std::max(0.f, 2.f * leps[0].pt * MET_pt * (1.f - std::cos(_dphi(leps[0].phi, MET_phi)))));
  }
  if (leps.size() > 1) {
    sum_pt += leps[1].pt;
    dphi_ll = _dphi(leps[0].phi, leps[1].phi);
    dr_ll = _dr(leps[0].eta, leps[0].phi, leps[1].eta, leps[1].phi);
    ROOT::Math::PtEtaPhiMVector p0(leps[0].pt, leps[0].eta, leps[0].phi, leps[0].m);
    ROOT::Math::PtEtaPhiMVector p1(leps[1].pt, leps[1].eta, leps[1].phi, leps[1].m);
    mll = (p0 + p1).M();
  }

  return RVec<float>{lead_pt, sum_pt, dphi_ll, dr_ll, mll, mt};
}

inline float _mjj(const RVec<float>& Jet_pt, const RVec<float>& Jet_eta, const RVec<float>& Jet_phi, const RVec<float>& Jet_mass,
                  const RVec<int>& jidx, int a, int b) {
  if (jidx.size() <= (size_t)std::max(a,b)) return 0.f;
  const int ia = jidx[a];
  const int ib = jidx[b];
  if (ia < 0 || ib < 0) return 0.f;
  if ((size_t)ia >= Jet_pt.size() || (size_t)ib >= Jet_pt.size()) return 0.f;
  ROOT::Math::PtEtaPhiMVector p0(Jet_pt[ia], Jet_eta[ia], Jet_phi[ia], Jet_mass[ia]);
  ROOT::Math::PtEtaPhiMVector p1(Jet_pt[ib], Jet_eta[ib], Jet_phi[ib], Jet_mass[ib]);
  return (p0 + p1).M();
}

inline float _min_dphi_met_jets(float MET_phi, const RVec<float>& Jet_phi, const RVec<int>& jidx, int maxJets = 4) {
  float best = 0.f;
  bool init = false;
  for (int r = 0; r < maxJets; ++r) {
    if (jidx.size() <= (size_t)r) break;
    const int i = jidx[r];
    if (i < 0 || (size_t)i >= Jet_phi.size()) continue;
    const float d = _dphi(MET_phi, Jet_phi[i]);
    if (!init || d < best) { best = d; init = true; }
  }
  return init ? best : 0.f;
}

inline float _ht_pt30(const RVec<float>& Jet_pt) {
  float ht = 0.f;
  for (auto pt : Jet_pt) if (pt > 30.f) ht += pt;
  return ht;
}

inline float _njet_pt30(const RVec<float>& Jet_pt) {
  int n = 0;
  for (auto pt : Jet_pt) if (pt > 30.f) ++n;
  return float(n);
}
"""
    )


def build_feature_rdf(input_files):
    import ROOT  # type: ignore

    _declare_helpers()
    df = ROOT.RDataFrame("Events", input_files)

    # Sorted indices by pT (descending) for per-object leading/subleading features.
    df = df.Define("mu_idx", "_argsort_desc(Muon_pt)")  # RVec<int>
    df = df.Define("el_idx", "_argsort_desc(Electron_pt)")
    df = df.Define("j_idx", "_argsort_desc(Jet_pt)")

    # Direct/event-level
    df = df.Define("nJet_pt30", "_njet_pt30(Jet_pt)")
    df = df.Define("HT", "_ht_pt30(Jet_pt)")

    # Lepton combined vars
    df = df.Define(
        "lepvars",
        "_lepton_pair_vars(Muon_pt, Muon_eta, Muon_phi, Electron_pt, Electron_eta, Electron_phi, MET_pt, MET_phi)",
    )
    df = df.Define("LeadLepton_pt", "lepvars[0]")
    df = df.Define("sum_pt_leptons", "lepvars[1]")
    df = df.Define("delta_phi_ll", "lepvars[2]")
    df = df.Define("delta_R_ll", "lepvars[3]")
    df = df.Define("M_ll", "lepvars[4]")
    df = df.Define("MT_lep_MET", "lepvars[5]")

    # ST and ratios
    df = df.Define("ST", "HT + MET_pt + sum_pt_leptons")
    df = df.Define("HT_ratio", "(HT + MET_pt) > 0 ? (HT / (HT + MET_pt)) : 0.f")
    df = df.Define("MET_pt_HT_ratio", "HT > 0 ? (MET_pt / HT) : 0.f")

    # Muons (lead/sublead)
    for r in [0, 1]:
        df = df.Define(f"Muon_pt_{r}", f"_safe_get(Muon_pt, mu_idx, {r})")
        df = df.Define(f"Muon_eta_{r}", f"_safe_get(Muon_eta, mu_idx, {r})")
        df = df.Define(f"Muon_phi_{r}", f"_safe_get(Muon_phi, mu_idx, {r})")

    # Electrons (lead/sublead)
    for r in [0, 1]:
        df = df.Define(f"Electron_pt_{r}", f"_safe_get(Electron_pt, el_idx, {r})")
        df = df.Define(f"Electron_eta_{r}", f"_safe_get(Electron_eta, el_idx, {r})")
        df = df.Define(f"Electron_phi_{r}", f"_safe_get(Electron_phi, el_idx, {r})")

    # Jets (lead..4th)
    for r in [0, 1, 2, 3]:
        df = df.Define(f"Jet_pt_{r}", f"_safe_get(Jet_pt, j_idx, {r})")
        df = df.Define(f"Jet_eta_{r}", f"_safe_get(Jet_eta, j_idx, {r})")
        df = df.Define(f"Jet_phi_{r}", f"_safe_get(Jet_phi, j_idx, {r})")

    df = df.Define("Jet_mass_0", "_safe_get(Jet_mass, j_idx, 0)")
    df = df.Define("Jet_btagDeepB_0", "_safe_get(Jet_btagDeepB, j_idx, 0)")
    df = df.Define("Jet_btagDeepB_1", "_safe_get(Jet_btagDeepB, j_idx, 1)")

    # Dijet masses
    df = df.Define("M_jj_01", "_mjj(Jet_pt, Jet_eta, Jet_phi, Jet_mass, j_idx, 0, 1)")
    df = df.Define("M_jj_12", "_mjj(Jet_pt, Jet_eta, Jet_phi, Jet_mass, j_idx, 1, 2)")

    # Angles: MET vs jets
    df = df.Define("delta_phi_MET_j0", "_dphi(MET_phi, Jet_phi_0)")
    df = df.Define("delta_phi_MET_j1", "_dphi(MET_phi, Jet_phi_1)")
    df = df.Define("min_delta_phi_MET_jets", "_min_dphi_met_jets(MET_phi, Jet_phi, j_idx, 4)")

    # Jets angular
    df = df.Define("delta_R_j0_j1", "_dr(Jet_eta_0, Jet_phi_0, Jet_eta_1, Jet_phi_1)")

    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", action="append", required=True, help="Input ROOT file(s), can be root://...")
    parser.add_argument("--out", required=True, help="Output ROOT file path (inside mounted /work).")
    parser.add_argument("--max-events", type=int, default=200000, help="Optional event cap (per all inputs).")
    args = parser.parse_args()

    import ROOT  # type: ignore

    input_files = args.input
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    df = build_feature_rdf(input_files)
    if args.max_events is not None and args.max_events > 0:
        df = df.Range(args.max_events)

    columns = [
        # Event-level
        "nMuon",
        "nElectron",
        "nJet",
        "MET_pt",
        "MET_phi",
        "MET_sumEt",
        # Muons
        "Muon_pt_0",
        "Muon_eta_0",
        "Muon_phi_0",
        "Muon_pt_1",
        "Muon_eta_1",
        "Muon_phi_1",
        # Electrons
        "Electron_pt_0",
        "Electron_eta_0",
        "Electron_phi_0",
        "Electron_pt_1",
        "Electron_eta_1",
        "Electron_phi_1",
        # Jets 0-3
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
        # Derived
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

    # Snapshot to ROOT
    df.Snapshot("Features", str(out_path), columns)
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()

