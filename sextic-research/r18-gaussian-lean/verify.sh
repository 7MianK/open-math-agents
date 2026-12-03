#!/usr/bin/env bash
set -eu
proof_dir=$(cd "$(dirname "$0")" && pwd)
project=/workspace/lean-check
if [ "$#" -ge 1 ]; then project=$1; shift; fi
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
export PATH="$HOME/.elan/bin:$PATH"
cd "$project"
lake env lean --version
git -C .lake/packages/mathlib rev-parse HEAD
lake env lean --root="$proof_dir" -o "$build_dir/GaussianSix.olean" "$proof_dir/GaussianSix.lean"
lake env sh -c 'export LEAN_PATH="$1:$LEAN_PATH"; shift; exec leanchecker -v "$@" GaussianSix' gaussiansix "$build_dir" "$@"
echo 'leanchecker exited successfully'
