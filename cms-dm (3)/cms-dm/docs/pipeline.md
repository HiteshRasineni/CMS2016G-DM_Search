# Full pipeline: NanoAOD → Features → good-lumi filter

## Steps (automated by `run_full_pipeline.sh`)

1. **Process NanoAOD files**  
   Uses `run_all_nanoaod_features.sh`, which:
   - Reads the file list from `scripts/nanoaod_jetht_130000_filelist.txt` (or lists via `xrdfs` if available).
   - For each file: downloads from EOS (`xrdcp`), runs `make_features_root.C`, writes `outputs/jetht_features/<basename>_features.root`.

2. **Filter by good lumi**  
   For each `*_features.root`, runs `filter_features_by_lumis.py` with `processedLumis.json` and writes `*_features_goodlumis.root`.

## Prerequisites

- Docker container `cmsopendata` with project at `/work/OneDrive/Documents/cms-dm`.
- `processedLumis.json` in the project root (from CERN Open Data dataset record).
- For step 2 inside the container: `python3` and `pip install uproot numpy`.  
  If not available in the container, run the filter on the host after copying the feature files.

## Final command (run manually)

From your host (e.g. Windows), with the project mounted in the container at `/work/OneDrive/Documents/cms-dm`:

```bash
docker exec cmsopendata bash -lc "bash /work/OneDrive/Documents/cms-dm/scripts/run_full_pipeline.sh"
```

This runs the full process: download NanoAOD from EOS → make Features → filter by processed lumis. Outputs are under `outputs/jetht_features/` (`*_features.root` and `*_features_goodlumis.root`).

### Parallel download + process

To run multiple files at once (faster when you have many files in the list), set `PARALLEL` before the pipeline:

```bash
docker exec cmsopendata bash -lc "PARALLEL=4 bash /work/OneDrive/Documents/cms-dm/scripts/run_full_pipeline.sh"
```

That runs up to 4 download+process jobs in parallel. Default is 1 (sequential). Don’t set too high or EOS and your machine may be overloaded; 2–4 is usually enough.

---

# Streaming workflow (recommended): no full download, one output file

This workflow **does not download** the full NanoAOD files. It streams them via XRootD (`root://...`), filters events by `processedLumis.json` on-the-fly, computes the 50 features, and writes **one** ROOT file for the entire dataset.

## Steps (automated by `run_streaming_pipeline.sh`)

1. **Generate good_lumis.txt** from `processedLumis.json` (run `scripts/json_to_goodlumis.py`).
2. **Stream all files** listed in `docs/rootsurl` (or `FILELIST`) via XRootD; ROOT reads only the branches needed for the 50 features.
3. **Filter** events by good run/lumi (from good_lumis.txt).
4. **Compute** the 50 derived features (same logic as `make_features_root.C`).
5. **Write** a single ROOT file: `outputs/DerivedFeatures.root` with one TTree `Features` (52 branches: run, luminosityBlock + 50 features).

## Prerequisites

- ROOT with XRootD support (to open `root://eospublic.cern.ch/...`).
- `processedLumis.json` in the project root.
- File list with one `root://` URL per line (e.g. `docs/rootsurl`).
- Python 3 (for `json_to_goodlumis.py`).

## Commands

**Inside Docker (cmsopendata):**

```bash
docker exec cmsopendata bash -lc "FILELIST=/work/OneDrive/Documents/cms-dm/docs/rootsurl bash /work/OneDrive/Documents/cms-dm/scripts/run_streaming_pipeline.sh"
```

**On host** (if ROOT with XRootD is installed):

```bash
cd /path/to/cms-dm
FILELIST=docs/rootsurl OUTFILE=outputs/DerivedFeatures.root bash scripts/run_streaming_pipeline.sh
```

Optional env vars:
- `MAXEVENTS=10000` – test on the first 10k events (default: all events, `-1`).
- `PARALLEL=4` – run 4 ROOT processes in parallel (each streams a chunk of files), then merge with `hadd`. Default 1 (single process).
- `NTHREADS=4` – RDataFrame threads per process (`ROOT::EnableImplicitMT`). Default 4.
- `BATCH_SIZE=50` – files per batch when using the progress bar (single-process mode). Default 50.

Example with 4 parallel workers and 4 threads each:
```bash
docker exec cmsopendata bash -lc "FILELIST=/work/.../docs/rootsurl PARALLEL=4 NTHREADS=4 bash /work/.../scripts/run_streaming_pipeline.sh"
```
