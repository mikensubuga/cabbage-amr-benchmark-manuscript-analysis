#!/usr/bin/env bash
# Unpack the data archive into this folder and check every file against DATA_MANIFEST.tsv.
#
#   scripts/fetch_data.sh                              download from Zenodo (URL below) and unpack
#   scripts/fetch_data.sh ~/Downloads/cabbage-amr-benchmark-data.zip   unpack a copy you downloaded yourself
#                                                      (e.g. from a Zenodo share link before the record is public)
set -euo pipefail
cd "$(dirname "$0")/.."
ZENODO_URL="https://zenodo.org/records/24140886/files/cabbage-amr-benchmark-data.zip"   # doi:10.5281/zenodo.24140886
ZIP="${1:-}"
if [[ -z "$ZIP" ]]; then
  ZIP=cabbage-amr-benchmark-data.zip
  curl -L --fail -o "$ZIP" "$ZENODO_URL?download=1" || {
    echo "Download failed. Until the Zenodo record is public, download the archive from the share link you were sent"
    echo "and run: scripts/fetch_data.sh <path to cabbage-amr-benchmark-data.zip>"; exit 1; }
fi
unzip -o -q "$ZIP"
python3 scripts/check_data.py
