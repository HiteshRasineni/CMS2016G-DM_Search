// Create a compact ROOT file containing the 50-feature table (Features TTree).
//
// Usage (inside CMS Open Data container):
//   root -l -b -q 'make_features_root.C("root://...file.root", "/work/.../outputs/features.root", 50000)'
//
// Notes:
// - Reads NanoAOD Events via XRootD
// - Writes a single tree "Features" with 50 branches (see docs/features_50_list.md)
// - Features are reconstructed / event-level only (no gen-level truth required)

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "ROOT/RDataFrame.hxx"
#include "ROOT/RVec.hxx"
#include "TSystem.h"

using ROOT::VecOps::RVec;

static inline float _dphi(float a, float b) {
  float d = std::fmod(a - b, 2.0f * float(M_PI));
  if (d > float(M_PI)) d -= 2.0f * float(M_PI);
  if (d <= -float(M_PI)) d += 2.0f * float(M_PI);
  return std::fabs(d);
}

static inline float _dr(float eta1, float phi1, float eta2, float phi2) {
  const float deta = eta1 - eta2;
  const float dphi = _dphi(phi1, phi2);
  return std::sqrt(deta * deta + dphi * dphi);
}

static inline void _p4(float pt, float eta, float phi, float m, float& px, float& py, float& pz, float& e) {
  px = pt * std::cos(phi);
  py = pt * std::sin(phi);
  pz = pt * std::sinh(eta);
  e = std::sqrt(std::max(0.f, px * px + py * py + pz * pz + m * m));
}

static inline float _inv_mass2(float pt0, float eta0, float phi0, float m0,
                               float pt1, float eta1, float phi1, float m1) {
  float px0, py0, pz0, e0;
  float px1, py1, pz1, e1;
  _p4(pt0, eta0, phi0, m0, px0, py0, pz0, e0);
  _p4(pt1, eta1, phi1, m1, px1, py1, pz1, e1);
  const float px = px0 + px1;
  const float py = py0 + py1;
  const float pz = pz0 + pz1;
  const float e = e0 + e1;
  const float m2 = e * e - (px * px + py * py + pz * pz);
  return std::max(0.f, m2);
}

static inline float _inv_mass(float pt0, float eta0, float phi0, float m0,
                              float pt1, float eta1, float phi1, float m1) {
  return std::sqrt(_inv_mass2(pt0, eta0, phi0, m0, pt1, eta1, phi1, m1));
}

static inline RVec<int> _argsort_desc(const RVec<float>& v) {
  RVec<int> idx(v.size());
  for (size_t i = 0; i < v.size(); ++i) idx[i] = int(i);
  std::sort(idx.begin(), idx.end(), [&](int a, int b) { return v[a] > v[b]; });
  return idx;
}

static inline float _safe_get(const RVec<float>& v, const RVec<int>& idx, int rank, float fill = 0.f) {
  if (rank < 0) return fill;
  if (idx.size() <= (size_t)rank) return fill;
  const int i = idx[rank];
  if (i < 0 || (size_t)i >= v.size()) return fill;
  return v[i];
}

static inline float _ht_pt30(const RVec<float>& Jet_pt) {
  float ht = 0.f;
  for (auto pt : Jet_pt) {
    if (pt > 30.f) ht += pt;
  }
  return ht;
}

static inline float _njet_pt30(const RVec<float>& Jet_pt) {
  int n = 0;
  for (auto pt : Jet_pt) {
    if (pt > 30.f) ++n;
  }
  return float(n);
}

static inline float _mjj(const RVec<float>& Jet_pt,
                         const RVec<float>& Jet_eta,
                         const RVec<float>& Jet_phi,
                         const RVec<float>& Jet_mass,
                         const RVec<int>& jidx,
                         int a, int b) {
  if (jidx.size() <= (size_t)std::max(a, b)) return 0.f;
  const int ia = jidx[a];
  const int ib = jidx[b];
  if (ia < 0 || ib < 0) return 0.f;
  if ((size_t)ia >= Jet_pt.size() || (size_t)ib >= Jet_pt.size()) return 0.f;
  return _inv_mass(Jet_pt[ia], Jet_eta[ia], Jet_phi[ia], Jet_mass[ia],
                   Jet_pt[ib], Jet_eta[ib], Jet_phi[ib], Jet_mass[ib]);
}

static inline float _min_dphi_met_jets(float MET_phi,
                                      const RVec<float>& Jet_phi,
                                      const RVec<int>& jidx,
                                      int maxJets = 4) {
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

// Returns: [LeadLepton_pt, sum_pt_leptons, delta_phi_ll, delta_R_ll, M_ll, MT_lep_MET]
static inline RVec<float> _lepton_pair_vars(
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
    mll = _inv_mass(leps[0].pt, leps[0].eta, leps[0].phi, leps[0].m,
                    leps[1].pt, leps[1].eta, leps[1].phi, leps[1].m);
  }

  return RVec<float>{lead_pt, sum_pt, dphi_ll, dr_ll, mll, mt};
}

void make_features_root(const char* input, const char* out, long long maxEvents = 50000) {
  // Prepare output dir
  std::string outPath(out);
  const auto slash = outPath.find_last_of('/');
  if (slash != std::string::npos) {
    const std::string outDir = outPath.substr(0, slash);
    gSystem->mkdir(outDir.c_str(), /*recursive=*/true);
  }

  ROOT::RDataFrame df0("Events", input);

  // Sort indices by pT for consistent leading/subleading definitions
  auto df1 = df0.Define("mu_idx", _argsort_desc, {"Muon_pt"})
                .Define("el_idx", _argsort_desc, {"Electron_pt"})
                .Define("j_idx",  _argsort_desc, {"Jet_pt"});

  // HT and jet counts
  auto df2 = df1.Define("nJet_pt30", _njet_pt30, {"Jet_pt"})
                .Define("HT", _ht_pt30, {"Jet_pt"});

  // Combined lepton vars
  auto df3 = df2.Define("lepvars", _lepton_pair_vars,
                        {"Muon_pt","Muon_eta","Muon_phi","Electron_pt","Electron_eta","Electron_phi","MET_pt","MET_phi"})
                .Define("LeadLepton_pt", "lepvars[0]")
                .Define("sum_pt_leptons", "lepvars[1]")
                .Define("delta_phi_ll", "lepvars[2]")
                .Define("delta_R_ll", "lepvars[3]")
                .Define("M_ll", "lepvars[4]")
                .Define("MT_lep_MET", "lepvars[5]");

  // ST and ratios
  auto df4 = df3.Define("ST", "HT + MET_pt + sum_pt_leptons")
                .Define("HT_ratio", "(HT + MET_pt) > 0 ? (HT / (HT + MET_pt)) : 0.f")
                .Define("MET_pt_HT_ratio", "HT > 0 ? (MET_pt / HT) : 0.f");

  // Muons lead/sublead
  auto df5 = df4
      .Define("Muon_pt_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Muon_pt","mu_idx"})
      .Define("Muon_eta_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Muon_eta","mu_idx"})
      .Define("Muon_phi_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Muon_phi","mu_idx"})
      .Define("Muon_pt_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Muon_pt","mu_idx"})
      .Define("Muon_eta_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Muon_eta","mu_idx"})
      .Define("Muon_phi_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Muon_phi","mu_idx"});

  // Electrons lead/sublead
  auto df6 = df5
      .Define("Electron_pt_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Electron_pt","el_idx"})
      .Define("Electron_eta_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Electron_eta","el_idx"})
      .Define("Electron_phi_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Electron_phi","el_idx"})
      .Define("Electron_pt_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Electron_pt","el_idx"})
      .Define("Electron_eta_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Electron_eta","el_idx"})
      .Define("Electron_phi_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Electron_phi","el_idx"});

  // Jets 0..3
  auto df7 = df6
      .Define("Jet_pt_0",  [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Jet_pt","j_idx"})
      .Define("Jet_eta_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Jet_eta","j_idx"})
      .Define("Jet_phi_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Jet_phi","j_idx"})
      .Define("Jet_pt_1",  [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Jet_pt","j_idx"})
      .Define("Jet_eta_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Jet_eta","j_idx"})
      .Define("Jet_phi_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Jet_phi","j_idx"})
      .Define("Jet_pt_2",  [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 2); }, {"Jet_pt","j_idx"})
      .Define("Jet_eta_2", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 2); }, {"Jet_eta","j_idx"})
      .Define("Jet_phi_2", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 2); }, {"Jet_phi","j_idx"})
      .Define("Jet_pt_3",  [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 3); }, {"Jet_pt","j_idx"})
      .Define("Jet_eta_3", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 3); }, {"Jet_eta","j_idx"})
      .Define("Jet_phi_3", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 3); }, {"Jet_phi","j_idx"});

  // Jet mass and b-tag (DeepCSV)
  auto df8 = df7
      .Define("Jet_mass_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Jet_mass","j_idx"})
      .Define("Jet_btagDeepB_0", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 0); }, {"Jet_btagDeepB","j_idx"})
      .Define("Jet_btagDeepB_1", [](const RVec<float>& v, const RVec<int>& idx){ return _safe_get(v, idx, 1); }, {"Jet_btagDeepB","j_idx"});

  // Dijet masses
  auto df9 = df8
      .Define("M_jj_01", [](const RVec<float>& pt,const RVec<float>& eta,const RVec<float>& phi,const RVec<float>& m,const RVec<int>& idx){ return _mjj(pt,eta,phi,m,idx,0,1); },
              {"Jet_pt","Jet_eta","Jet_phi","Jet_mass","j_idx"})
      .Define("M_jj_12", [](const RVec<float>& pt,const RVec<float>& eta,const RVec<float>& phi,const RVec<float>& m,const RVec<int>& idx){ return _mjj(pt,eta,phi,m,idx,1,2); },
              {"Jet_pt","Jet_eta","Jet_phi","Jet_mass","j_idx"});

  // Angles: MET vs jets
  auto df10 = df9
      .Define("delta_phi_MET_j0", [](float metphi, float jphi){ return _dphi(metphi, jphi); }, {"MET_phi","Jet_phi_0"})
      .Define("delta_phi_MET_j1", [](float metphi, float jphi){ return _dphi(metphi, jphi); }, {"MET_phi","Jet_phi_1"})
      .Define("min_delta_phi_MET_jets", [](float metphi, const RVec<float>& jetphi, const RVec<int>& idx){ return _min_dphi_met_jets(metphi, jetphi, idx, 4); },
              {"MET_phi","Jet_phi","j_idx"});

  // Jet-jet angular
  auto df11 = df10.Define("delta_R_j0_j1", [](float e0,float p0,float e1,float p1){ return _dr(e0,p0,e1,p1); },
                          {"Jet_eta_0","Jet_phi_0","Jet_eta_1","Jet_phi_1"});

  // Event cap for quick iteration (always Range to keep a single RDF type).
  const long long nTake = (maxEvents > 0) ? maxEvents : std::numeric_limits<long long>::max();
  auto dfFinal = df11.Range(nTake);

  // Snapshot: use original NanoAOD scalars for nMuon/nElectron/nJet/MET_* where available.
  // run, luminosityBlock: for filtering with processedLumis.json (CERN Open Data good lumi).
  const std::vector<std::string> cols = {
      "run","luminosityBlock",
      "nMuon","nElectron","nJet","MET_pt","MET_phi","MET_sumEt",
      "Muon_pt_0","Muon_eta_0","Muon_phi_0","Muon_pt_1","Muon_eta_1","Muon_phi_1",
      "Electron_pt_0","Electron_eta_0","Electron_phi_0","Electron_pt_1","Electron_eta_1","Electron_phi_1",
      "Jet_pt_0","Jet_eta_0","Jet_phi_0","Jet_pt_1","Jet_eta_1","Jet_phi_1",
      "Jet_pt_2","Jet_eta_2","Jet_phi_2","Jet_pt_3","Jet_eta_3","Jet_phi_3",
      "HT","ST","M_ll","M_jj_01","M_jj_12",
      "delta_phi_MET_j0","delta_phi_MET_j1","min_delta_phi_MET_jets",
      "delta_R_j0_j1","delta_phi_ll","delta_R_ll",
      "Jet_btagDeepB_0","Jet_btagDeepB_1",
      "MT_lep_MET","HT_ratio","MET_pt_HT_ratio",
      "nJet_pt30","Jet_mass_0","LeadLepton_pt","sum_pt_leptons"
  };

  dfFinal.Snapshot("Features", outPath.c_str(), cols);
  printf("Wrote Features tree to: %s\n", outPath.c_str());
}

