#!/usr/bin/env bash
# Runs the tests and every experiment with the commands of README.md.
set -e
cd "$(dirname "$0")"

python -m pytest
python -m exp.exp1
python -m exp.exp2
python -m exp.exp3
python -m exp.exp3 --check
python -m exp.exp3 --step-check
python -m exp.exp4
