#!/usr/bin/env python3
"""
Filter a Features ROOT file to events whose (run, luminosityBlock) are in
processedLumis.json (CERN Open Data good-lumi index).

Usage:
  python scripts/filter_features_by_lumis.py \\
    --input outputs/features_sm_jetht_40M.root \\
    --lumis processedLumis.json \\
    --output outputs/features_sm_jetht_40M_goodlumis.root

Requires: uproot, numpy (and processedLumis.json from the dataset record).
"""

import argparse
import json


def load_processed_lumis(path):
    """Load processedLumis.json; return dict run -> list of [lumi_min, lumi_max]."""
    with open(path) as f:
        return json.load(f)


def is_lumi_in_ranges(lumi, ranges):
    """True if lumi is inside any [a, b] in ranges (inclusive)."""
    for a, b in ranges:
        if a <= lumi <= b:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description="Filter Features ROOT by processedLumis.json")
    ap.add_argument("--input", required=True, help="Input Features ROOT file")
    ap.add_argument("--lumis", required=True, help="processedLumis.json path")
    ap.add_argument("--output", required=True, help="Output Features ROOT file")
    ap.add_argument("--tree", default="Features", help="Tree name (default: Features)")
    ap.add_argument("--run-branch", default="run", help="Run branch name")
    ap.add_argument("--lumi-branch", default="luminosityBlock",
                    help="Luminosity block branch (e.g. luminosityBlock or LuminosityBlock)")
    args = ap.parse_args()

    processed = load_processed_lumis(args.lumis)

    try:
        import uproot
        import numpy as np
    except ImportError as e:
        raise SystemExit("Need uproot and numpy. Install with: pip install uproot numpy") from e

    with uproot.open(args.input) as f:
        tree = f[args.tree]
        branches = tree.keys()
        if args.run_branch not in branches:
            raise SystemExit(f"Run branch '{args.run_branch}' not in tree. Branches: {list(branches)}")
        lumi_name = args.lumi_branch
        if lumi_name not in branches:
            alt = "LuminosityBlock" if args.lumi_branch == "luminosityBlock" else "luminosityBlock"
            if alt in branches:
                lumi_name = alt
            else:
                raise SystemExit(f"Lumi branch '{args.lumi_branch}' or '{alt}' not in tree. Branches: {list(branches)}")

        # Read run and lumi (and all others for filtering)
        run_arr = tree[args.run_branch].array(library="np")
        lumi_arr = tree[lumi_name].array(library="np")

    # Build mask: event is kept if (run, lumi) is in processed lumis
    mask = np.zeros(len(run_arr), dtype=bool)
    for i in range(len(run_arr)):
        run = int(run_arr[i])
        lumi = int(lumi_arr[i])
        ranges = processed.get(str(run), [])
        if is_lumi_in_ranges(lumi, ranges):
            mask[i] = True

    n_keep = int(mask.sum())
    n_tot = len(mask)
    print(f"Events: {n_tot} total, {n_keep} in processedLumis ({100.0 * n_keep / n_tot:.2f}%)")

    with uproot.open(args.input) as f:
        tree = f[args.tree]
        # Read all branches and filter
        data = {}
        for b in tree.keys():
            data[b] = tree[b].array(library="np")[mask]

    with uproot.recreate(args.output) as out:
        out[args.tree] = data

    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
