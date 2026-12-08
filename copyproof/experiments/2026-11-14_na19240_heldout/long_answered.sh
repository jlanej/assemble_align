#!/usr/bin/env bash
# The run with long reads, made again with every request to the alignment file answered
# (added 2026-12-08; README, "Corrected on 8 December 2026").
#
# In the run of 14 November 3 of the 3,082 requests to the remote alignment failed, and the
# pipeline does not ask again. This script completes the table on a copy of that run, lets the
# frozen code make the issue list from it through the record's own driver, makes the record's
# tables again with tables.py and after.py, and sets every one of them beside the committed table.
#
#   long_answered.sh DATA COPY [THREADS]
#
# DATA is the data root; nothing that it holds is changed. COPY is a new folder for this script
# alone (about 1 GB, on any disk; it may lie under DATA/work, beside the stored runs). PY names the
# Python to use where the checkout has no .venv of its own.
#   COPY/code                           a checkout of the record's commit, whose src/ and engine/ are the frozen ones
#   COPY/root                           a stand-in data root: links into DATA for everything but the run with long reads
#   COPY/root/work/rung6/NA19240_long   the copy of the stored run: completed, then run again
#   COPY/experiments                    this record's tables, made again from COPY/root
#   COPY/logs
# The run's own files and the recruited reads are copied; the scan, the windows and the clusters
# of the scored run are linked, as in the stored run, and are only read. Network: the alignment
# file is read by region at the places that had no answer and at the 55 joins through N, which the
# pipeline asks about in every run. A run that is complete in COPY is not made again.
set -euo pipefail
D=${1:?data root}; COPY=${2:?a folder for the copy}; T=${3:-10}
E=$(cd "$(dirname "$0")" && pwd); here=$(cd "$E/../.." && pwd)
PY=${PY:-$here/.venv/bin/python}
RECORD_COMMIT=7c53bc9ea4252a423fa1908a6b2e229ef7bd7adf   # "Rung 6: the held-out test on NA19240, run": the scripts of the record over the frozen code
log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }

[ -d "$D/work/rung6/NA19240_long" ] || { log "no stored run under $D/work/rung6"; exit 1; }
mkdir -p "$COPY"
D=$(cd "$D" && pwd -P); COPY=$(cd "$COPY" && pwd -P)
case $COPY/ in "$D"/work/rung6/*) log "the copy must not lie inside the stored runs"; exit 1 ;; esac
code=$COPY/code/copyproof; R=$COPY/root; W=$R/work/rung6; L=$W/NA19240_long
X=$COPY/experiments; A=$X/2026-11-14_na19240_heldout
mkdir -p "$COPY/logs" "$W" "$A"

# 1. the code: the record's commit, with the engine built from it
if [ ! -d "$COPY/code/.git" ]; then
  git clone --quiet --shared --no-checkout "$(git -C "$here" rev-parse --show-toplevel)" "$COPY/code"
  git -C "$COPY/code" checkout --quiet --detach "$RECORD_COMMIT"
fi
[ -e "$code/.venv" ] || ln -s "$(dirname "$(dirname "$PY")")" "$code/.venv"
(cd "$code/engine" && cargo build --release --locked --quiet)
log "code: $(git -C "$COPY/code" log --oneline -1); engine $(shasum -a 256 "$code/engine/target/release/cpk" | cut -c1-16)"

# 2. the stand-in data root: every input and every other run is a link; nothing named NA19240_long is
for d in hprc_r2 hgsvc3 kmerdb nygc ref; do [ -e "$R/$d" ] || ln -s "$D/$d" "$R/$d"; done
[ -e "$R/work/plant" ] || ln -s "$D/work/plant" "$R/work/plant"
for f in "$D"/work/rung6/*; do
  b=$(basename "$f")
  case $b in NA19240_long|NA19240_long.*) continue ;; esac
  [ -e "$W/$b" ] || [ -L "$W/$b" ] || ln -s "$f" "$W/$b"
done
for f in "$W"/NA19240_long*; do
  [ ! -L "$f" ] || { log "$f is a link: a run would write into the stored run"; exit 1; }
done

# 3. the copy of the stored run, without its cards (the run draws them again)
if [ ! -d "$L" ]; then
  log "copying the stored run"
  mkdir "$L.tmp"
  rsync -a --exclude cards --exclude missing "$D/work/rung6/NA19240_long/" "$L.tmp/"
  mkdir "$L.tmp/missing"
  cp -p "$D"/work/rung6/NA19240_long/missing/* "$L.tmp/missing/"
  mv "$L.tmp" "$L"
fi
[ -d "$L/missing" ] && [ ! -L "$L/missing" ] || { log "the recruited reads of the copy are a link"; exit 1; }

# 4. the places without an answer, asked again with the frozen code; then the record's driver
BAM=$(sed -n 's/^BAM=//p' "$code/scripts/run_na19240_heldout.sh")
if [ ! -e "$COPY/done" ]; then
  "$PY" "$E/long_answered.py" ask "$L" --src "$code/src" --bam "$BAM" 2>&1 | tee -a "$COPY/logs/ask.log"
  before=$(shasum -a 256 "$L/unsupported_points.tsv" | cut -d' ' -f1)
  for try in 1 2 3; do  # a failed request at a join stops the pipeline: it is started again
    bash "$code/scripts/run_na19240_heldout.sh" "$R" "$T" long score_long 2>&1 | tee -a "$COPY/logs/driver.log" && break
    [ "$try" -lt 3 ] || { log "the driver failed three times"; exit 1; }
    sleep 60
  done
  # the pipeline reused the completed table when it left the file as it was
  [ "$(shasum -a 256 "$L/unsupported_points.tsv" | cut -d' ' -f1)" = "$before" ] \
    || { log "the pipeline asked the long reads again instead of reading the completed table"; exit 1; }
  date '+%F %T' > "$COPY/done"
fi

# 5. the record's tables from the stand-in root, by the record's scripts as committed
[ -e "$X/2026-11-13_hg01943_trio" ] || ln -s "$code/experiments/2026-11-13_hg01943_trio" "$X/2026-11-13_hg01943_trio"
"$PY" "$code/experiments/2026-11-14_na19240_heldout/tables.py" "$R" "$A" > "$COPY/logs/tables.log" 2>&1
"$PY" "$code/experiments/2026-11-14_na19240_heldout/after.py" "$R" "$A" > "$COPY/logs/after.log" 2>&1

# 6. beside the stored run and the committed tables
"$PY" "$E/long_answered.py" tables "$D" "$R" "$A" "$E" 2>&1 | tee "$COPY/logs/compare.log"
log "done"
