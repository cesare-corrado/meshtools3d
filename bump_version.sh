#!/bin/bash
#
# Sets the meshtools3d version in the two places that hold it:
#   VERSION (single source of truth, read by CMake) and the README title.
# Usage: ./bump_version.sh X.Y.Z    (run it on a release/X.Y.Z branch)
#
set -e

if [ "$#" -ne 1 ] || ! [[ "$1" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    echo "Usage: $0 X.Y.Z  (semantic version, e.g. 1.0.0)" >&2
    exit 1
fi

new="$1"
cd "$(dirname "$0")"
old=$(head -n 1 VERSION)

printf '%s\n' "${new}" > VERSION
# README title: "# meshtools3d" or "# meshtools3d vX.Y.Z" becomes "# meshtools3d vNEW"
sed -i "1s/^# meshtools3d.*/# meshtools3d v${new}/" README.md

echo "Version: ${old} -> ${new}"
echo "Updated: VERSION, README.md (title)"
echo "Next: commit on release/${new}, merge into main (--no-ff), tag v${new}"
