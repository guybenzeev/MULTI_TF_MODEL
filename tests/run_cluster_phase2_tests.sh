#!/usr/bin/env sh
set -eu
cd "$(dirname "$0")/.."
python=${PYTHON:-python3}
build_dir=${BUILD_DIR:-build}
status=0
make BUILD_DIR="$build_dir" PYTHON="$python" "$@" all test test-python || status=1
PYTHONPATH="$build_dir:python${PYTHONPATH:+:$PYTHONPATH}" MPLBACKEND=Agg \
    "$python" python/cluster_tracking_phase1_tests.py || status=1
make BUILD_DIR="$build_dir" "$@" test-cluster-phase2 || status=1
exit "$status"
