#!/bin/bash
# Run locally on the lab server, from anywhere:
#   workflow/run_snakemake.sh              # download what is missing, index, table
#   workflow/run_snakemake.sh --refresh    # re-query NCBI first (new assemblies)
#   workflow/run_snakemake.sh -n           # dry run
# Other arguments are passed to snakemake. Run long jobs inside tmux/screen.
set -eo pipefail   # no -u: conda activate scripts reference unset variables

cd "$(dirname "$0")"
args=()
for a in "$@"; do
    if [[ "$a" == "--refresh" ]]; then
        args+=(--forcerun query_ncbi)
    else
        args+=("$a")
    fi
done
echo "Host: $(hostname)  Start: $(date)  Arguments: ${args[*]}"
snakemake --version

snakemake \
    --configfile ../config/server.yaml \
    --workflow-profile profiles/local \
    "${args[@]}"

echo "End: $(date)"
