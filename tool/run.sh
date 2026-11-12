#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 5 ]; then
  echo "usage: $0 <contigs.fna> <depth.tsv> <bams> <out.tsv> <threads>" >&2
  exit 2
fi

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS="$5"
export OPENBLAS_NUM_THREADS="$5"
export MKL_NUM_THREADS="$5"
export NUMEXPR_NUM_THREADS="$5"

exec python3 "$DIR/metabin.py" "$@"
