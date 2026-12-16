#!/bin/bash
# Build PIP (branch nei, COMMIT from env.sh) on Isambard 3, on a login node:
#   bash PIP/scripts/isambard3/build.sh
# The build goes to $SRC; check $SRC/build.log if it fails (module names, compiler flags: env.sh).
HERE=$(cd "$(dirname "$0")" && pwd); . "$HERE/env.sh"
mkdir -p "$WORK"; cd "$WORK"
BUILD_ONLY=1 bash "$HERE/../sprec_reconnection.sh"
