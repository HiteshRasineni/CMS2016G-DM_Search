# Extended feature set (50 observables)

All features are defined so they can be derived from both **NanoAOD (SM)** and **MiniAOD (DM)**. Event-level and kinematic only; no generator-level at inference.

| # | Feature | Description |
|---|---------|-------------|
| **Group 1: Event-level & multiplicities** |
| 1 | `nMuon` | Number of muons |
| 2 | `nElectron` | Number of electrons |
| 3 | `nJet` | Number of jets |
| 4 | `MET_pt` | Missing transverse momentum magnitude |
| 5 | `MET_phi` | MET azimuth |
| 6 | `MET_sumEt` | Scalar sum E_T (MET component) |
| **Group 2: Leading muon** |
| 7 | `Muon_pt_0` | Leading muon pT |
| 8 | `Muon_eta_0` | Leading muon η |
| 9 | `Muon_phi_0` | Leading muon φ |
| **Group 3: Subleading muon** |
| 10 | `Muon_pt_1` | Subleading muon pT |
| 11 | `Muon_eta_1` | Subleading muon η |
| 12 | `Muon_phi_1` | Subleading muon φ |
| **Group 4: Leading electron** |
| 13 | `Electron_pt_0` | Leading electron pT |
| 14 | `Electron_eta_0` | Leading electron η |
| 15 | `Electron_phi_0` | Leading electron φ |
| **Group 5: Subleading electron** |
| 16 | `Electron_pt_1` | Subleading electron pT |
| 17 | `Electron_eta_1` | Subleading electron η |
| 18 | `Electron_phi_1` | Subleading electron φ |
| **Group 6: Jets 1–4** |
| 19 | `Jet_pt_0` | Leading jet pT |
| 20 | `Jet_eta_0` | Leading jet η |
| 21 | `Jet_phi_0` | Leading jet φ |
| 22 | `Jet_pt_1` | Subleading jet pT |
| 23 | `Jet_eta_1` | Subleading jet η |
| 24 | `Jet_phi_1` | Subleading jet φ |
| 25 | `Jet_pt_2` | Third jet pT |
| 26 | `Jet_eta_2` | Third jet η |
| 27 | `Jet_phi_2` | Third jet φ |
| 28 | `Jet_pt_3` | Fourth jet pT |
| 29 | `Jet_eta_3` | Fourth jet η |
| 30 | `Jet_phi_3` | Fourth jet φ |
| **Group 7: Scalar sums** |
| 31 | `HT` | Sum of jet pT (jets with pT > 30 GeV) |
| 32 | `ST` | HT + MET_pt + sum(leading lepton pT) |
| **Group 8: Invariant masses** |
| 33 | `M_ll` | Dilepton invariant mass (two leading leptons) |
| 34 | `M_jj_01` | Dijet mass (leading two jets) |
| 35 | `M_jj_12` | Dijet mass (2nd and 3rd jets) |
| **Group 9: Angular – MET vs jets** |
| 36 | `delta_phi_MET_j0` | Δφ(MET, leading jet) |
| 37 | `delta_phi_MET_j1` | Δφ(MET, subleading jet) |
| 38 | `min_delta_phi_MET_jets` | Min Δφ(MET, jets 0–3) |
| **Group 10: Angular – jets & leptons** |
| 39 | `delta_R_j0_j1` | ΔR between leading two jets |
| 40 | `delta_phi_ll` | Δφ between two leading leptons |
| 41 | `delta_R_ll` | ΔR between two leading leptons |
| **Group 11: B-tag** |
| 42 | `Jet_btagDeepB_0` | Leading jet DeepCSV b-tag |
| 43 | `Jet_btagDeepB_1` | Subleading jet DeepCSV b-tag |
| **Group 12: Transverse mass & ratios** |
| 44 | `MT_lep_MET` | Transverse mass: 2·pT_lep·MET_pt·(1 − cos Δφ) |
| 45 | `HT_ratio` | HT / (HT + MET_pt) |
| 46 | `MET_pt_HT_ratio` | MET_pt / HT (HT > 0) |
| **Group 13: Extra** |
| 47 | `nJet_pt30` | Number of jets with pT > 30 GeV |
| 48 | `Jet_mass_0` | Leading jet mass |
| 49 | `LeadLepton_pt` | Max(leading μ pT, leading e pT); 0 if none |
| 50 | `sum_pt_leptons` | Sum pT of first two leptons |

---

**Notes**

- Leading/subleading: index 0 = first, index 1 = second; use fill value (e.g. 0) when fewer objects exist.
- “Two leading leptons”: prefer muons if both channels present; or combine (e.g. leading μ and leading e) per your analysis definition.
- HT: sum over jets with pT > 30 GeV (or your chosen threshold, applied consistently in SM and DM).
- ST: HT + MET_pt + sum of leading lepton pT (or your chosen definition).
- B-tag: use `Jet_btagDeepB` in NanoAOD; equivalent from PAT in MiniAOD.
