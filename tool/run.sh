#!/bin/bash
set -euo pipefail
if [ "$#" -ne 3 ]; then echo "usage: run.sh manifest.tsv out.fa threads" >&2; exit 2; fi
dir=$(cd "$(dirname "$0")" && pwd)
if [[ ! -x "$dir/rill" ]]; then "$dir/build.sh"; fi
export OMP_NUM_THREADS="$3" OMP_DYNAMIC=false OMP_WAIT_POLICY=PASSIVE
export MALLOC_ARENA_MAX=4
exec "$dir/rill" "$1" "$2" "$3"
