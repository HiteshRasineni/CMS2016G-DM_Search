#!/usr/bin/env python3
"""Convert processedLumis.json to good_lumis.txt (run lumi_min lumi_max per line)."""
import json
import sys

def main():
    lumis_path = sys.argv[1] if len(sys.argv) > 1 else "processedLumis.json"
    out_path = sys.argv[2] if len(sys.argv) > 2 else "good_lumis.txt"
    with open(lumis_path) as f:
        data = json.load(f)
    with open(out_path, "w") as f:
        for run, ranges in data.items():
            for (lmin, lmax) in ranges:
                f.write(f"{run} {lmin} {lmax}\n")
    print(f"Wrote {out_path}")

if __name__ == "__main__":
    main()
