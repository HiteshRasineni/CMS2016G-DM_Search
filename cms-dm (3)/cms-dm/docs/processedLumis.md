# processedLumis.json (CERN Open Data index)

`processedLumis.json` is the **processed lumis** index file from the CERN Open Data portal for a given dataset. It does **not** list file names or paths.

## Format

- **Keys**: Run numbers (strings), e.g. `"279716"`, `"278820"`.
- **Values**: List of `[lumi_min, lumi_max]` ranges (inclusive) for that run.

Example:

```json
{
  "279716": [[1, 1658]],
  "278820": [[1, 1533]],
  "280249": [[1, 211], [213, 436], [439, 439], ...]
}
```

So run 279716 has good lumis 1–1658; run 280249 has several ranges (1–211, 213–436, etc.).

## What you can use it for

1. **Good-lumi filter**: Keep only events whose `(run, luminosityBlock)` fall inside these ranges (e.g. for official CMS good lumi).
2. **Validation**: Check that your processed events lie within these run/lumi ranges.
3. **Not for file discovery**: You cannot derive the list of `.root` files from this file. Use the portal’s file index or `xrdfs ls` for that.

## Usage in this project

- The Features tree can include `run` and `luminosityBlock` so you can filter later.
- The script `scripts/filter_features_by_lumis.py` reads a Features ROOT file and `processedLumis.json` and writes a ROOT file containing only events in the processed-lumis set.

## Where to get it

Download it from the dataset record on the CERN Open Data portal (e.g. “Index files” or “Additional files” section).
