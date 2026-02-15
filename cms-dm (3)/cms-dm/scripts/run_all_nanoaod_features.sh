#!/usr/bin/env bash
set -eo pipefail

# ========= CONFIG =========
EOS_DIR="root://eospublic.cern.ch//eos/opendata/cms/Run2016G/JetHT/NANOAOD/UL2016_MiniAODv2_NanoAODv9-v1/130000"
EOS_PATH="/eos/opendata/cms/Run2016G/JetHT/NANOAOD/UL2016_MiniAODv2_NanoAODv9-v1/130000"
OUTDIR="/work/OneDrive/Documents/cms-dm/outputs/jetht_features"
MAXEVENTS=-1   # -1 = ALL EVENTS
RUNNER="/work/OneDrive/Documents/cms-dm/scripts/run_make_features.sh"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Optional: file list when xrdfs is not available (one EOS path per line, e.g. /eos/opendata/.../file.root)
FILELIST="${FILELIST:-${SCRIPT_DIR}/nanoaod_jetht_130000_filelist.txt}"
# Number of parallel jobs (download + process). Set PARALLEL=4 (or N) to run N files at once.
PARALLEL="${PARALLEL:-1}"
# ==========================

mkdir -p "${OUTDIR}"

# List NanoAOD files: use xrdfs if available, else fall back to local file list
if command -v xrdfs &>/dev/null; then
  echo "▶ Listing NanoAOD files from EOS (xrdfs)..."
  FILES=$(xrdfs eospublic.cern.ch ls "${EOS_PATH}" | grep '\.root$')
elif [[ -f "${FILELIST}" ]]; then
  echo "▶ Using file list: ${FILELIST}"
  echo "▶ PARALLEL=${PARALLEL}"
  FILES=$(grep '\.root$' "${FILELIST}" | tr -d '\r')
else
  echo "ERROR: xrdfs not found and no file list at ${FILELIST}" >&2
  echo "Install xrootd-client (e.g. apt-get install xrootd-client) or create a file list:" >&2
  echo "  One EOS path per line: /eos/opendata/cms/Run2016G/JetHT/NANOAOD/.../130000/<filename>.root" >&2
  exit 1
fi

COUNT=0
PIDS=()
while IFS= read -r f || [[ -n "${f}" ]]; do
  f="${f//$'\r'/}"
  f=$(printf '%s' "${f}" | tr -d '\r')
  [[ -z "${f}" || "${f}" != *.root ]] && continue
  BASENAME=$(basename "${f}")
  OUT="${OUTDIR}/${BASENAME/.root/_features.root}"
  if [[ "${f}" == root://* ]]; then
    INPUT_URL="${f}"
  else
    INPUT_URL="root://eospublic.cern.ch/${f}"
  fi

  # Cap concurrency: wait for one job to finish when at PARALLEL limit (bash 4.3+ for wait -n)
  while [[ ${#PIDS[@]} -ge ${PARALLEL} ]]; do
    wait -n 2>/dev/null || wait
    NEW_PIDS=()
    for p in "${PIDS[@]}"; do kill -0 "$p" 2>/dev/null && NEW_PIDS+=("$p"); done
    PIDS=("${NEW_PIDS[@]}")
  done

  echo "▶ [$COUNT] Starting: ${BASENAME}"
  bash "${RUNNER}" "${INPUT_URL}" "${OUT}" "${MAXEVENTS}" &
  PIDS+=($!)
  COUNT=$((COUNT+1))
done <<< "${FILES}"

wait

echo "✅ Done. Processed ${COUNT} files."
