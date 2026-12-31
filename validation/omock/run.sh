#!/usr/bin/env bash
# 120 replicates. RSCRIPT_OMOCK: an Rscript that has omock; RSCRIPT_HITDS3: one that has hitds3 and duckdb.
set -eu; cd "$(dirname "$0")"; mkdir -p reps
export O="${RSCRIPT_OMOCK:-Rscript}" H="${RSCRIPT_HITDS3:-Rscript}"
one() { d="reps/$1.duckdb"; [ -s "reps/$1.csv" ] && return 0; rm -f "$d"
  "$O" make_omock.R $((1000 * $1)) 12000 "$d" 1 && "$H" fit.R "$d" "$1" "reps/$1.csv"; rm -f "$d"; }
export -f one; seq 1 "${N:-120}" | xargs -P "${JOBS:-2}" -I{} bash -c 'one {}'
"$H" summarise.R
