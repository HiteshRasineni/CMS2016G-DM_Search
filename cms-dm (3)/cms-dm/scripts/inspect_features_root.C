// Inspect a produced feature ROOT file.
//
// Usage option A (direct arg):
//   root -l -b -q 'inspect_features_root.C("/work/.../features.root")'
//
// Usage option B (recommended; avoids quoting issues in wrappers):
//   FEATURES_FILE=/work/.../features.root root -l -b -q inspect_features_root.C

#include "TFile.h"
#include "TTree.h"
#include <cstdio>

void inspect_features_root(const char* path) {
  TFile f(path, "READ");
  if (f.IsZombie()) {
    printf("Failed to open: %s\n", path);
    return;
  }
  f.ls();
  auto* t = (TTree*)f.Get("Features");
  if (!t) {
    printf("No TTree named 'Features'\n");
    return;
  }
  printf("Entries: %lld\n", (long long)t->GetEntries());
  printf("Branches: %d\n", t->GetListOfBranches() ? t->GetListOfBranches()->GetEntries() : -1);
  t->Print();
}

void inspect_features_root() {
  const char* path = gSystem->Getenv("FEATURES_FILE");
  if (!path || !path[0]) {
    printf("Set env var FEATURES_FILE to the ROOT file to inspect.\n");
    return;
  }
  inspect_features_root(path);
}

