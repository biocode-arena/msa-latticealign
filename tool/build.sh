#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
g++ -static-libstdc++ -static-libgcc -O3 -std=c++17 -fopenmp "$here/aligner.cpp" -o "$here/aligner"
