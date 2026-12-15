#!/bin/bash
# Makes the archive for the GitHub releases from a Docker image of meshtools3d.
# usage: ci/make_archive.sh <image> <output folder>
set -eu
image=$1
root=$(realpath "$(dirname "$0")/..")
mkdir -p "$2"
out=$(realpath "$2")
name=meshtools3d-$(cat "$root/VERSION")-linux-x86_64
work=$out/$name
rm -rf "$work"
mkdir -p "$work/lib" "$work/licenses"

container=$(docker create "$image")
trap 'docker rm "$container" > /dev/null' EXIT
docker cp "$container:/installs/meshtools3D_build/meshtools3d" "$work/"
# TBB: the shared libraries that the program looks for in lib (rpath)
docker cp "$container:/installs/meshtools3D_build/lib/." "$work/lib/"
docker cp "$container:/installs/licenses/." "$work/licenses/"
cp "$root/LICENSE" "$root/README.md" "$root/data-template" "$work/"

tar czf "$out/$name.tar.gz" -C "$out" "$name"
(cd "$out" && sha256sum "$name.tar.gz" > "$name.tar.gz.sha256")
echo "$out/$name.tar.gz"
