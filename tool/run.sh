#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
if [[ ! -x "$ROOT/assembler" || ! -x "$ROOT/preprocess" || ! -x "$ROOT/assembler_wide" || ! -x "$ROOT/fuse" ]]; then
    "$ROOT/build.sh"
fi
exec python3 "$ROOT/driver.py" "$@"
