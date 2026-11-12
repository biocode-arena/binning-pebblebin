#!/bin/sh
# Entry point: run.sh <contigs.fna> <depth.tsv> <bams_manifest|-> <out.tsv> <threads>
DIR="$(cd "$(dirname "$0")" && pwd)"
exec python3 -I "$DIR/binner.py" "$@"
