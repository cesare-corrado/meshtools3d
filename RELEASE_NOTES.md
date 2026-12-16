This version uses CGAL 6.2.1 instead of CGAL 4.8.2, so **the meshes differ from v1.2.0**. On the examples and on 3 hearts the volume of each label is within 0.1 % of v1.2.0, the quality is similar, and meshing is 12 to 27 % faster. For CGAL 4.8.2, use v1.2.0.

## Please check your meshes

* **Parallel meshing (`meshing/parallel=1`) can leave holes in thin walls**: in 9 of 40 parallel runs of `examples/thinWall` (1 of 24 with v1.2.0). The cause is in CGAL. Sequential meshing (the default) does not have this problem: use it when walls are thin.
* **A topology check now runs at the end of meshing.** It prints the number of solids, closed surfaces, pinch vertices, non-manifold edges and open edges, and a warning if there are defects. Compare the number of surfaces with your segmentation.

## New

* Executables for **macOS** (Intel: macOS 10.13 or later; Apple Silicon: macOS 11 or later) and **Windows** (64 bit). They mesh sequentially only (no TBB).
* `meshing/fix_pinches=1`: removes the few tetrahedra that make pinches (the solid touches itself at a point or an edge), then checks again. Holes cannot be fixed in this way.
* `meshing/topology_tags=2,103,...`: the check and `fix_pinches` use only these labels (for example without the blood pools). A group of tetrahedra next to a label that is not checked gets that label; a group on the outer surface is removed.
* If the mesh is empty (CGAL found no initial points, for example in a bent pipe), meshtools3d meshes again with initial points in each region of the image, and prints a warning.
* `meshing/initial_points_per_region=1`: always use initial points in each region. `meshing/initial_points_min_voxels` (default 100): smaller regions, for example stray voxels, get no initial points.

## Changed

* Linux executable and Docker image: built on AlmaLinux 8, so they need glibc 2.28 or later (for example RHEL/Rocky/Alma 8, Debian 10, Ubuntu 20.04).
* To compile: CGAL 6.0 or later, Boost 1.74 or later (headers only), a C++17 compiler and CMake 3.22 or later. See README.md.
* Text output files have `\n` line ends on all systems.

## Known limits

* `meshing/parallel=1`: the mesh changes from run to run, and thin walls can get holes (see above).
* The macOS executable for Intel is built for macOS 10.13, but it is tested only on macOS 15.

## Download

Linux:

```sh
tar xzf meshtools3d-2.0.0-linux-x86_64.tar.gz
./meshtools3d-2.0.0-linux-x86_64/meshtools3d --version
```

Keep the folder `lib` next to the program.

macOS: `meshtools3d-2.0.0-macos-x86_64.tar.gz` (Intel) or `meshtools3d-2.0.0-macos-arm64.tar.gz` (Apple Silicon), then as on Linux. If macOS blocks the program (it is not signed), run `xattr -d com.apple.quarantine meshtools3d` in its folder.

Windows: extract `meshtools3d-2.0.0-windows-x86_64.zip` and run `meshtools3d.exe -f data` in a terminal.

The `.sha256` file of each archive is its checksum.
With Docker: `docker pull ccorrado14/meshtools3d:2.0.0`
