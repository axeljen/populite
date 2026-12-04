#!/bin/bash
set -eu

mkdir -p "$PREFIX/bin"
cp "$SRC_DIR/populite.py" "$PREFIX/bin/populite"
chmod +x "$PREFIX/bin/populite"
