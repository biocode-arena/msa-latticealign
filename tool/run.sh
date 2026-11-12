#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$here/aligner" ]; then "$here/build.sh"; fi
exec "$here/aligner" "$1" "$2" "${3:-1}"
