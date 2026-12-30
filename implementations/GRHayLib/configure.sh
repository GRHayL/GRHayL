#!/bin/sh
# Cactus builds the Radiation sources directly through the thorn symlinks.
set -eu
thorn=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
include="${SCRATCH_BUILD:?}/build/GRHayLib/include"
make -s -f "$thorn/../../scripts/scattering/tables.mk" NRPYL_INCLUDE="$include" scattering-headers >&2
echo "INCLUDE_DIRECTORY $include"
