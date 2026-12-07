#!/usr/bin/env bash
# Moved to mapping/star_bulk_rnaseq.sh (settings in mapping/mapping.conf). Kept so old calls still work:
#   bash star_bulk_rnaseq.sh samples.tsv <species|index_dir> output_dir [threads] [count_column]
# Index-building commands: README.md, "Mapping".
exec bash "$(dirname "${BASH_SOURCE[0]}")/mapping/star_bulk_rnaseq.sh" "$@"
