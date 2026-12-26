#!/usr/bin/env bash

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
	echo "Usage: $(basename "$0") YOUR_RDS_PATH OUT_H5AD_PATH [ASSAY]"
	exit 1
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

Rscript "$SCRIPT_DIR/rds_2_anndata.R" "$@"

echo "Done."
