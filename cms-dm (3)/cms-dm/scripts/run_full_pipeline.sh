#!/usr/bin/env bash
# Full pipeline: list NanoAOD files → download + make Features → filter by processedLumis.json
set -eo pipefail

PROJECT="/work/OneDrive/Documents/cms-dm"
OUTDIR="${PROJECT}/outputs/jetht_features"
LUMIS="${PROJECT}/processedLumis.json"
RUNNER_ALL="${PROJECT}/scripts/run_all_nanoaod_features.sh"
FILTER_SCRIPT="${PROJECT}/scripts/filter_features_by_lumis.py"

echo "========== Step 1: Process all NanoAOD files (download + make Features) =========="
export FILELIST PARALLEL
bash "${RUNNER_ALL}"

echo ""
echo "========== Step 2: Filter Features by processedLumis.json (good lumi) =========="
if [[ ! -f "${LUMIS}" ]]; then
  echo "⚠ processedLumis.json not found at ${LUMIS}; skipping good-lumi filter."
  echo "  Place processedLumis.json in project root to enable this step."
  exit 0
fi

if ! command -v python3 &>/dev/null; then
  echo "⚠ python3 not found; skipping good-lumi filter."
  echo "  Run the filter on the host: python3 scripts/filter_features_by_lumis.py --input <features.root> --lumis processedLumis.json --output <out.root>"
  exit 0
fi

# Ensure uproot/numpy for filter (optional; may already be installed)
python3 -c "import uproot, numpy" 2>/dev/null || {
  echo "⚠ uproot or numpy not found; skipping good-lumi filter."
  echo "  Install with: pip install uproot numpy"
  echo "  Then run: python3 scripts/filter_features_by_lumis.py --input <features.root> --lumis processedLumis.json --output <out.root>"
  exit 0
}

COUNT=0
for F in "${OUTDIR}"/*_features.root; do
  [[ -f "${F}" ]] || continue
  BASE=$(basename "${F}" _features.root)
  OUT_GOOD="${OUTDIR}/${BASE}_features_goodlumis.root"
  echo "▶ Filtering: ${BASE}_features.root → ${BASE}_features_goodlumis.root"
  python3 "${FILTER_SCRIPT}" --input "${F}" --lumis "${LUMIS}" --output "${OUT_GOOD}"
  COUNT=$((COUNT + 1))
done

if [[ ${COUNT} -eq 0 ]]; then
  echo "⚠ No *_features.root files found in ${OUTDIR}."
else
  echo "✅ Filtered ${COUNT} feature file(s). Good-lumi outputs in ${OUTDIR}/*_features_goodlumis.root"
fi
