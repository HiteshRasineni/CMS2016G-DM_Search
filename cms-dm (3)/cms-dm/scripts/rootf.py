import uproot

file = uproot.open("outputs/features_sm_jetht_40M.root")

# list contents
print(file.keys())
tree = file["Features"]      # ← uproot ignores the ;1 automatically
print(tree.keys())