#!/bin/sh
set -eu
headers=${NODE_INCLUDE_DIR:-"$(node -p "require('node:path').resolve(process.execPath,'../../include/node')")"}
test -f "$headers/node_api.h" || {
  echo 'Point NODE_INCLUDE_DIR at the directory containing node_api.h' >&2
  exit 1
}
set --
if [ "${POWERLAW_OPENMP:-0}" = 1 ]; then set -- -fopenmp; fi
"${CXX:-g++}" "$@" -std=c++17 -O3 -fPIC -shared -Wall -Wextra -DNAPI_VERSION=8 \
  -I"$headers" -I"$(node -p "require('node-addon-api').include_dir")" \
  native/solver.cpp native/addon.cpp -o native/powerlaw.node

