#!/usr/bin/env bash
# Simulate, fit both tools, summarise. RSCRIPT_OHDSI: an Rscript that has CohortMethod; RSCRIPT_HITDS3: one that has hitds3 and duckdb.
set -eu; cd "$(dirname "$0")"; mkdir -p runs
export O="${RSCRIPT_OHDSI:-Rscript}" H="${RSCRIPT_HITDS3:-Rscript}" CM="${WITH_COHORTMETHOD:-1}"
one() { s=$1; i=$2; d="runs/$s.$i.duckdb"; rm -rf "$d"*; seed=$((i * 100)); u=1; r=""
  [ "$s" = none ] && u=0; [ "$s" = rare ] && { seed=$((i * 100 + 7)); r=rare; }
  "$O" simulate.R $seed 12000 "$d" $u $r
  for k in known all; do [ -s "runs/$s.$i.$k.csv" ] || "$H" fit_hitds3.R "$d" "runs/$s.$i.$k.csv" $k; done
  if [ "$CM" = 1 ] && { [ "$s" != rare ] || [ "$i" -le 24 ]; }; then [ -s "runs/$s.$i.cm.csv" ] || "$O" fit_cohortmethod.R "$d" "runs/$s.$i.cm.csv"; fi
  rm -rf "$d"*; }
export -f one
{ seq 1 "${N_HIDDEN:-24}" | sed 's/^/hidden /'; seq 101 $((100 + ${N_NONE:-12})) | sed 's/^/none /'; seq 1 "${N_RARE:-60}" | sed 's/^/rare /'; } | xargs -P "${JOBS:-2}" -L1 bash -c 'one $0 $1'
"$H" collect.R && "$H" summarise.R && "$H" decompose.R
