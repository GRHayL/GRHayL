#!/bin/sh
# Cactus builds the Radiation sources directly through the thorn symlinks.
set -eu
thorn=$(CDPATH= cd -P "$(dirname "$0")" && pwd)
include="${SCRATCH_BUILD:?}/build/GRHayLib/include"
python3 "$thorn/../../tools/neps/emit_tables.py" "$include/ghl_m1_neutrino_inelastic_table.h"
echo "INCLUDE_DIRECTORY $include"
