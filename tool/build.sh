#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ASSEMBLER_BUILD_TMP="$(mktemp -d "$PWD/.compile.XXXXXX")"
export TMPDIR="$ASSEMBLER_BUILD_TMP"
trap 'rm -rf "$ASSEMBLER_BUILD_TMP"' EXIT
compile() {
    local target="$1"
    shift
    if ! g++ -O3 -std=c++17 -fopenmp -pthread -static-libstdc++ -static-libgcc "$@" -o "$target.new"; then
        rm -f "$target.new"
        return 1
    fi
    chmod 755 "$target.new"
    mv -f "$target.new" "$target"
}
compile assembler assembler.cpp
compile preprocess preprocess.cpp
compile assembler_wide -DWIDE_KEY assembler.cpp
compile fuse fuse.cpp
