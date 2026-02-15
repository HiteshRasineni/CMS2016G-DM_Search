#!/usr/bin/env bash
# New workflow: stream ROOT files via XRootD (no download), filter by processedLumis,
# compute 50 features, write one DerivedFeatures.root.
# PARALLEL > 1: run that many ROOT processes (each stream a chunk of files), then merge.
# NTHREADS: RDataFrame threads per process (EnableImplicitMT). Default 4.
set -eo pipefail

PROJECT="${CMSDM_PROJECT:-/work/OneDrive/Documents/cms-dm}"
FILELIST="${FILELIST:-${PROJECT}/docs/rootsurl}"
LUMIS_JSON="${LUMIS_JSON:-${PROJECT}/processedLumis.json}"
GOOD_LUMIS="${PROJECT}/good_lumis.txt"
OUTFILE="${OUTFILE:-${PROJECT}/outputs/DerivedFeatures.root}"
# Use part-specific folder (outputs/29/) when OUTFILE is .../DerivedFeatures_part_NN.root
# This avoids parallel runs overwriting each other's intermediate batch files.
if [[ "${OUTFILE}" =~ DerivedFeatures_part_([0-9]+)\.root$ ]]; then
  PART_NUM="${BASH_REMATCH[1]}"
  BASE_OUTDIR="$(dirname "${OUTFILE}")"
  OUTDIR="${BASE_OUTDIR}/${PART_NUM}"
  OUTFILE="${OUTDIR}/DerivedFeatures.root"
else
  OUTDIR="$(dirname "${OUTFILE}")"
fi
MACRO="${PROJECT}/scripts/make_features_streaming.C"
JSON_TO_LUMIS="${PROJECT}/scripts/json_to_goodlumis.py"
MAXEVENTS="${MAXEVENTS:--1}"
PARALLEL="${PARALLEL:-1}"
NTHREADS="${NTHREADS:-4}"
BATCH_SIZE="${BATCH_SIZE:-50}"
CHUNK_PREFIX="${CHUNK_PREFIX:-${OUTDIR}/.stream_chunk}"

mkdir -p "${OUTDIR}"

if [[ ! -f "${LUMIS_JSON}" ]]; then
  echo "ERROR: processedLumis.json not found at ${LUMIS_JSON}" >&2
  exit 1
fi
if [[ ! -f "${FILELIST}" ]]; then
  echo "ERROR: File list not found at ${FILELIST}" >&2
  exit 1
fi

echo "▶ Generating good_lumis.txt from processedLumis.json..."
python3 "${JSON_TO_LUMIS}" "${LUMIS_JSON}" "${GOOD_LUMIS}"
# When using part-specific OUTDIR, copy good_lumis there so parallel runs don't race on the same file
if [[ -n "${PART_NUM:-}" ]]; then
  cp -f "${GOOD_LUMIS}" "${OUTDIR}/good_lumis.txt"
  GOOD_LUMIS="${OUTDIR}/good_lumis.txt"
fi

# If running inside CMS container, source entrypoint so root is available
if [[ -f /opt/cms/entrypoint.sh ]]; then
  set --
  source /opt/cms/entrypoint.sh >/dev/null
fi

# ROOT truncates macro paths at spaces (e.g. "cms-dm (3)"), causing "macro not found".
# Copy to a temp dir so path has no spaces; must keep basename make_features_streaming.C
# so ROOT finds the make_features_streaming() function.
_run_one() {
  local flist="$1" outpath="$2" batch="$3" nthreads="$4" progress_file="$5"
  local macro_to_use="${MACRO}"
  local tmp_dir=""
  if [[ "${MACRO}" == *" "* ]]; then
    tmp_dir="$(mktemp -d /tmp/cmsdm_macro_XXXXXX)"
    cp -f "${MACRO}" "${tmp_dir}/make_features_streaming.C"
    macro_to_use="${tmp_dir}/make_features_streaming.C"
  fi
  if [[ -n "${progress_file}" ]]; then
    root -l -b -q "${macro_to_use}(\"${flist}\", \"${GOOD_LUMIS}\", \"${outpath}\", ${MAXEVENTS}, ${batch}, ${nthreads}, \"${progress_file}\")"
  else
    root -l -b -q "${macro_to_use}(\"${flist}\", \"${GOOD_LUMIS}\", \"${outpath}\", ${MAXEVENTS}, ${batch}, ${nthreads})"
  fi
  [[ -n "${tmp_dir}" ]] && rm -rf "${tmp_dir}"
}

_progress_bar() {
  local total_done=$1 total_files=$2 bar_width=40
  local pct=0 filled=0
  [[ ${total_files} -gt 0 ]] && pct=$(( 100 * total_done / total_files ))
  [[ ${total_files} -gt 0 ]] && filled=$(( bar_width * total_done / total_files ))
  [[ ${filled} -gt ${bar_width} ]] && filled=${bar_width}
  printf "\r  ["
  for ((i=0; i<bar_width; i++)); do
    [[ $i -lt $filled ]] && printf "=" || { [[ $i -eq $filled ]] && printf ">" || printf " "; }
  done
  printf "] %3d%% (%d/%d files) " "${pct}" "${total_done}" "${total_files}"
}

if [[ ${PARALLEL} -le 1 ]]; then
  echo "▶ Streaming files (single process, ${NTHREADS} threads)..."
  _run_one "${FILELIST}" "${OUTFILE}" "${BATCH_SIZE}" "${NTHREADS}" ""
else
  echo "▶ Splitting file list into ${PARALLEL} chunks..."
  NCHUNKS=$(python3 -c "
import sys
f = open(sys.argv[1])
lines = [l for l in f if '.root' in l]
f.close()
n, p = len(lines), int(sys.argv[2])
if p > n: p = n
size = (n + p - 1) // p if p else 0
prefix = sys.argv[3]
for i in range(p):
  start, end = i * size, min((i + 1) * size, n)
  open(prefix + str(i) + '.txt', 'w').writelines(lines[start:end])
print(p)
" "${FILELIST}" "${PARALLEL}" "${CHUNK_PREFIX}")
  TOTAL_FILES=$(grep -c '\.root' "${FILELIST}" 2>/dev/null || echo "0")
  PROGRESS_PREFIX="${OUTDIR}/.stream_progress"
  for i in $(seq 0 $((NCHUNKS - 1))); do
    : > "${PROGRESS_PREFIX}_${i}"
  done
  echo "▶ Running ${NCHUNKS} streaming workers (${NTHREADS} threads each)..."
  PIDS=()
  for i in $(seq 0 $((NCHUNKS - 1))); do
    _run_one "${CHUNK_PREFIX}${i}.txt" "${OUTDIR}/DerivedFeatures_part_${i}.root" "${BATCH_SIZE}" "${NTHREADS}" "${PROGRESS_PREFIX}_${i}" &
    PIDS+=($!)
  done
  while true; do
    DONE=0
    RUNNING=0
    for p in "${PIDS[@]}"; do kill -0 "$p" 2>/dev/null && RUNNING=1; done
    [[ $RUNNING -eq 0 ]] && break
    for i in $(seq 0 $((NCHUNKS - 1))); do
      if [[ -f "${PROGRESS_PREFIX}_${i}" ]]; then
        read -r d t < "${PROGRESS_PREFIX}_${i}" 2>/dev/null
        [[ -n "${d}" ]] && DONE=$((DONE + d))
      fi
    done
    _progress_bar "$DONE" "$TOTAL_FILES"
    sleep 1
  done
  _progress_bar "$TOTAL_FILES" "$TOTAL_FILES"
  echo ""
  wait
  rm -f "${PROGRESS_PREFIX}"_*
  echo "▶ Merging ${NCHUNKS} part files into ${OUTFILE}..."
  hadd -f "${OUTFILE}" "${OUTDIR}"/DerivedFeatures_part_*.root
  rm -f "${OUTDIR}"/DerivedFeatures_part_*.root "${CHUNK_PREFIX}"*.txt
fi

echo "✅ Done. Output: ${OUTFILE}"
