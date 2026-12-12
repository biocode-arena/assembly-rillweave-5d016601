#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -O3 -march=native -std=c++17 -fopenmp -DNDEBUG -o rill main.cpp -l:libz.so.1
