This version makes the topology check at the end of meshing stricter, and adds options to stop a pipeline when the mesh topology is wrong. The meshing itself is the same as in v2.0.0: without `fix_pinches`, the meshes do not change.

## Please check your meshes

* **Surfaces are now counted differently.** Two surfaces that touch at one point now count as two, not one, and the point is reported as a defect (surface pinch vertex). So the number of surfaces in the log can be higher than with v2.0.0.
* **`meshing/fix_pinches=1` now does more**: it also fixes surface pinches (see below). With it, the mesh can differ from v2.0.0.

## New

* **Surface pinch vertices**: a point where two surfaces, or two parts of one surface, touch while the solid around it is connected (for example two blood pools that touch through the wall at one point). They are counted as defects. With `fix_pinches=1`, the tetrahedra out of the solid around the point (for example blood pool) get the label of the wall next to them, so that the wall separates the two sides. A surface pinch with the void (outside the mesh) on both sides is only reported.
* **Genus of each surface** in the log (`Surface genus (largest surface first): 0 0 0`): 0 for a closed surface without tunnels.
* **Expected topology**: `meshing/expected_solids`, `meshing/expected_surfaces` and `meshing/expected_genus` (-1, the default, means no check). If the mesh does not match, meshtools3d still writes all the outputs, prints one line `TOPOLOGY CHECK FAILED: ...` on stderr, and exits with code 2. Code 1 still means an error (for example no mesh). Example for a heart with epicardium and two endocardia: `meshing/expected_surfaces=3 meshing/expected_genus=0`.

## Tests on 48 hearts

With `topology_tags=2,103,201,202,203,204 fix_pinches=1 expected_surfaces=3 expected_genus=0`, in sequential and parallel runs (96 runs), the exit code agreed in every run with an independent topology check:

* Sequential: 46 of 48 clean, the same cases as with v2.0.0 and `fix_pinches`.
* Parallel: 45 of 48 clean. The result changes from run to run.

## Known limits

* `fix_pinches` does not remove non-manifold edges (3 of these 96 runs) or surface pinches with the void on both sides (1 heart).
* `meshing/parallel=1`: the mesh changes from run to run, and thin walls can get holes. Use sequential meshing (the default) when walls are thin.
* The macOS executable for Intel is built for macOS 10.13, but it is tested only on macOS 15.

## Download

Linux:

```sh
tar xzf meshtools3d-2.1.0-linux-x86_64.tar.gz
./meshtools3d-2.1.0-linux-x86_64/meshtools3d --version
```

Keep the folder `lib` next to the program.

macOS: `meshtools3d-2.1.0-macos-x86_64.tar.gz` (Intel) or `meshtools3d-2.1.0-macos-arm64.tar.gz` (Apple Silicon), then as on Linux. If macOS blocks the program (it is not signed), run `xattr -d com.apple.quarantine meshtools3d` in its folder.

Windows: extract `meshtools3d-2.1.0-windows-x86_64.zip` and run `meshtools3d.exe -f data` in a terminal.

The `.sha256` file of each archive is its checksum.
With Docker: `docker pull ccorrado14/meshtools3d:2.1.0`
