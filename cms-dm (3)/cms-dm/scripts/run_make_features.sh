#!/usr/bin/env bash
# Note: avoid `set -u` because CMSSW environment scripts may reference
# not-yet-defined variables during setup.
set -eo pipefail

IN="${1:?missing input file URL}"
OUT="${2:?missing output ROOT path}"
N="${3:-10000}"

# The CMS Open Data entrypoint script uses positional parameters ($1, $2, ...).
# Clear them before sourcing to avoid it interpreting our IN/OUT arguments.
set --
source /opt/cms/entrypoint.sh >/dev/null

MACRO="/work/OneDrive/Documents/cms-dm/scripts/make_features_root.C"

# Write to a temp file first (avoid leaving a zombie/partial output on failures).
TMP="${OUT}.tmp"
rm -f "${TMP}"

# ROOT in this environment can be finicky with direct XRootD streaming.
# If input is remote, copy it locally first via xrdcp (still uses XRootD transport).
IN_USE="${IN}"
LOCAL_IN=""
if [[ "${IN}" == root://* ]]; then
  LOCAL_IN="$(mktemp /tmp/nanoaod_XXXXXX.root)"
  if ! xrdcp -f "${IN}" "${LOCAL_IN}"; then
    echo "ERROR: xrdcp failed for ${IN}" >&2
    rm -f "${LOCAL_IN}"
    exit 1
  fi
  if [[ ! -s "${LOCAL_IN}" ]]; then
    echo "ERROR: xrdcp produced empty or missing file for ${IN}" >&2
    rm -f "${LOCAL_IN}"
    exit 1
  fi
  IN_USE="${LOCAL_IN}"
fi

# Pass a single, properly-quoted C++ expression to ROOT.
root -l -b -q "${MACRO}(\"${IN_USE}\",\"${TMP}\",${N})"

mv -f "${TMP}" "${OUT}"

if [[ -n "${LOCAL_IN}" ]]; then
  rm -f "${LOCAL_IN}"
fi

