#!/bin/sh
set -eu
cd "$(dirname "$0")"
for s in verify controls series direct refine
do
    python3 -B "$s.py"
done
