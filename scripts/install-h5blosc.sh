#!/bin/bash
# Put the blosc HDF5 filter plugin (libh5blosc.so: blosc with zstd, built in) into
# <install>/lib/hdf5/plugin, where edep-sim looks for it first. It is taken from
# the hdf5plugin wheel on PyPI, or from a wheel file given as the 2nd argument.
#   scripts/install-h5blosc.sh <install prefix> [hdf5plugin wheel]
set -euo pipefail
PREFIX=$1; WHEEL=${2:-}; VERSION=5.1.0
DEST=$PREFIX/lib/hdf5/plugin
if [ -z "$WHEEL" ]; then
    TMP=$(mktemp -d -p "${TMPDIR:-/tmp}" 2>/dev/null || mktemp -d -p /tmp); trap 'rm -rf "$TMP"' EXIT
    python3 -m pip download --no-deps --only-binary=:all: --platform manylinux2014_x86_64 \
        --python-version 3.11 -d "$TMP" "hdf5plugin==$VERSION" >/dev/null
    WHEEL=$(ls "$TMP"/hdf5plugin-*.whl)
fi
mkdir -p "$DEST"
python3 - "$WHEEL" "$DEST" <<'PY'
import sys, zipfile, os
w, dest = sys.argv[1:]
with zipfile.ZipFile(w) as z:
    data = z.read('hdf5plugin/plugins/libh5blosc.so')
open(os.path.join(dest, 'libh5blosc.so'), 'wb').write(data)
PY
echo "installed $DEST/libh5blosc.so (from $(basename "$WHEEL"))"
