#!/usr/bin/env bash
set -euo pipefail

# Usage: run_fwd1d_wsl.sh <layered_model> <source_prm> <grid_file> <fields_prefix> [fake_lat fake_lon]
# Must be invoked from the repository root or a parent that contains ./FWD1D

if [ "$#" -lt 4 ]; then
  echo "Usage: $0 <layered_model> <source_prm> <grid_file> <fields_prefix> [fake_lat fake_lon]"
  exit 2
fi

LAYER="$1"
SRC="$2"
GRID="$3"
PREFIX="$4"
shift 4

if [ $# -eq 2 ]; then
  FAKE_LAT="$1"
  FAKE_LON="$2"
  echo "Running: ./FWD1D $LAYER $SRC $GRID $PREFIX $FAKE_LAT $FAKE_LON"
  ./FWD1D "$LAYER" "$SRC" "$GRID" "$PREFIX" "$FAKE_LAT" "$FAKE_LON"
else
  echo "Running: ./FWD1D $LAYER $SRC $GRID $PREFIX"
  ./FWD1D "$LAYER" "$SRC" "$GRID" "$PREFIX"
fi

echo "FWD1D finished"
