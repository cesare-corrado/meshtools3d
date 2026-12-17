#!/bin/bash
# Runs meshtools3d on the synthetic examples and checks the results.
# usage: tests/run_tests.sh <meshtools3d executable>
set -u
exe=$(realpath "$1")
root=$(realpath "$(dirname "$0")/..")
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
failed=0
python=$(command -v python3 || command -v python)  # python on Windows

# check <text> <command...>: the command must succeed
check()
{
  local text=$1
  shift
  if "$@" > "$out/check.log" 2>&1
  then
    echo "ok      $text"
  else
    echo "FAILED  $text"
    tail -n 20 "$out/check.log"
    failed=1
  fi
}

# run <name> <example> [options]: CARP text output in $out/<name>/mesh
run()
{
  local name=$1 example=$2
  shift 2
  mkdir -p "$out/$name"
  (cd "$root/examples/$example" &&
   "$exe" -f data_* -out_dir "$out/$name" -out_name mesh output/out_carp=1 "$@")
}

must_stop() { ! run "$@"; }
same_size() { [ "$(wc -c < "$1" | tr -d " ")" -eq "$2" ]; }  # wc: also on macOS (no GNU stat)

version=$(cat "$root/VERSION")
check "version $version" test "$("$exe" --version)" = "meshtools3d $version"

check "thin wall: run" run thin thinWall
check "thin wall: mesh" "$python" "$root/tests/check_mesh.py" "$out/thin/mesh" --tets 76960 --surfaces 2
check "thin wall: second run" run thin2 thinWall
check "thin wall: both runs give the same mesh" cmp "$out/thin/mesh.elem" "$out/thin2/mesh.elem"
check "thin wall: both runs give the same points" cmp "$out/thin/mesh.pts" "$out/thin2/mesh.pts"
export TBB_NUM_THREADS=2
# parallel meshing changes from run to run and can leave holes in thin walls:
# only check that it runs
check "parallel: run" run par thinWall meshing/parallel=1
unset TBB_NUM_THREADS

tets=$(head -n 1 "$out/thin/mesh.elem")
points=$(head -n 1 "$out/thin/mesh.pts")
check "binary CARP: run" run bin thinWall output/out_carp_binary=1
check "binary CARP: .belem size" same_size "$out/bin/mesh.belem" $((1024 + 24*tets))
check "binary CARP: .bpts size" same_size "$out/bin/mesh.bpts" $((1024 + 12*points))
check "binary CARP: .blon size" same_size "$out/bin/mesh.blon" $((1024 + 12*tets))

check "out_lon=0: run" run nolon thinWall output/out_lon=0
check "out_lon=0: no .lon file" test ! -e "$out/nolon/mesh.lon"

check "several labels: run" run labels sphereMultilabel
check "several labels: mesh" "$python" "$root/tests/check_mesh.py" "$out/labels/mesh" --tets 280984 --surfaces 2

check "thickness, algorithm 1" run thick1 sphereCoarse4Thickness
check "thickness, algorithm 2" run thick2 sphereCoarse4Thickness -thickalgo 2
check "thickness: file written" test -s "$out/thick2/mesh_thickness.dat"

check "empty first mesh (bent pipe): run" run pipe pipeCoarse4Potential output/out_vtk=0 others/eval_thickness=0
check "empty first mesh (bent pipe): mesh" "$python" "$root/tests/check_mesh.py" "$out/pipe/mesh" --tets 879209 --surfaces 1

# exit_code <code> <run arguments...>: run must end with this exit code
exit_code() { local code=$1; shift; run "$@"; [ $? -eq "$code" ]; }
check "expected topology met: exit 0" exit_code 0 topo_ok thinWall meshing/expected_solids=1 meshing/expected_surfaces=2 meshing/expected_genus=0
check "expected topology not met: exit 2" exit_code 2 topo_bad thinWall meshing/expected_surfaces=3
check "expected topology not met: mesh written" test -s "$out/topo_bad/mesh.elem"

check "missing image: stops with an error" must_stop missing thinWall -seg_name missing.inr

if [ $failed -ne 0 ]
then
  echo "some tests FAILED"
  exit 1
fi
echo "all the tests passed"
