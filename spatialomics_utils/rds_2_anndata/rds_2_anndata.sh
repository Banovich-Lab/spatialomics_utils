#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 2 ]]; then
	echo "Usage: $(basename "$0") YOUR_RDS_PATH OUT_H5AD_PATH"
	exit 1
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

Rscript "$SCRIPT_DIR/rds_2_anndata.R" "$1" "$2"

echo "Done."
