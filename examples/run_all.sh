#!/usr/bin/env bash
set -eu

cd "$(dirname "$0")/.."

# Run each example with its own parameters without editing src/parameters.py.
run_dir=$(mktemp -d)
trap 'rm -rf "$run_dir"' EXIT
cp src/*.py "$run_dir/"

for example in API_MCM_1st API_MCM ISOP_MCM API2_GECKO_A; do
    echo "Running $example"
    cp "examples/scripts/parameters_${example}.py" "$run_dir/parameters.py"
    python -B "$run_dir/converter.py"
done
