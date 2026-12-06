#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."

args=()
run_tests=false
for arg in "$@"; do
  if [[ "$arg" == "--test" ]]; then
    run_tests=true
  else
    args+=("$arg")
  fi
done

cmake -B build -DCMAKE_BUILD_TYPE=Release "${args[@]}"
cmake --build build -j

if $run_tests; then
  ctest --test-dir build --output-on-failure
fi
