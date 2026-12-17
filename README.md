# meshtools3d v2.1.1

[![cppcheck](https://github.com/cesare-corrado/meshtools3d/actions/workflows/cppcheck.yml/badge.svg?branch=develop)](https://github.com/cesare-corrado/meshtools3d/actions/workflows/cppcheck.yml)

This project contains tools for creating 3D atrial mesh using the CGAL library (version 6.0 or later; for CGAL 4.8.2 use meshtools3d v1.2.0). The actual code take as input
a segmentation in .inr file is required. Possible outputs are:

* INRIA mesh files (.mesh), evaluated directly by CGAL
* Carp mesh file (.elem and .pts), together with a set of point lists belonging to extracted regions(.vtx files); the output can be rescaled according to carp units
* Carp mesh in binary format (.bpts, .belem and .blon; out_carp_binary = 1 in the output section), as read by openCARP and meshtool
* vtk files; the label of each tetrahedron is in the cell field `elemTag`

Some functionality are implemented but not used; in particular:

* triangle re-orientation with outward normals (when boudary is extracted)

### Surface region points
This functionality determines endo, epi,  mitral valves nodes, etc  on the boundary, when these region are constrained by another one.
Endocardium and Epicardium surfaces are given as output and determined as the regions with the largest number of points (epicardium)
and the second region with the largest number of points (endocardium) within the extracted ones.

## Download

### Linux executable

Download `meshtools3d-X.Y.Z-linux-x86_64.tar.gz` from the [releases page](https://github.com/cesare-corrado/meshtools3d/releases) (from v1.2.0), then:

```sh
tar xzf meshtools3d-X.Y.Z-linux-x86_64.tar.gz
./meshtools3d-X.Y.Z-linux-x86_64/meshtools3d -f data
```

No library has to be installed. Keep the folder `lib` next to the program.

### macOS and Windows executables

From v2.0.0 the releases page also has:

* `meshtools3d-X.Y.Z-macos-x86_64.tar.gz` (Intel, macOS 10.13 or later) and `meshtools3d-X.Y.Z-macos-arm64.tar.gz` (Apple Silicon, macOS 11 or later). If macOS blocks the program (it is not signed), run `xattr -d com.apple.quarantine meshtools3d` in its folder.
* `meshtools3d-X.Y.Z-windows-x86_64.zip` (64 bit). Run `meshtools3d.exe -f data` in a terminal.

They are built without TBB, so meshing is sequential (`meshing/parallel=1` is ignored, with a warning).

### Docker

The image is on Docker Hub, [`ccorrado14/meshtools3d`](https://hub.docker.com/r/ccorrado14/meshtools3d) (from v1.2.0). The folder with your files becomes `/data` inside Docker, so the paths in the data file must be relative to it, or start with `/data`:

```sh
docker run --rm --user $(id -u):$(id -g) -v /path/to/files:/data ccorrado14/meshtools3d 4 -f data
```

The first argument is the number of cores (`-a`: all of them); the others are the arguments of `meshtools3d`. `--user` makes you the owner of the output files.

To build the image yourself: `docker build -t meshtools3d .`

## Installation

To compile meshtools3d you need:

* CGAL 6.0 or later (header-only: download and extract it, see https://doc.cgal.org/latest/Manual/installation.html), with GMP and MPFR
* Boost 1.74 or later (headers only)
* a C++17 compiler (CGAL 6.2 needs GCC 13.3 or later) and CMake 3.22 or later
* optionally TBB (oneTBB), for parallel meshing and a parallel Laplace solver

```sh
mkdir build && cd build
cmake -DCGAL_DIR=<path_to_CGAL> ..
make
```

The `Dockerfile` shows a complete build, with all the versions that are tested.

## Run

Copy the `data-template` file to data, and edit the contents as appropriate:

```sh
cp data-template data
vim data
```

The segmentation section tells where input is located, the meshing section sets
the mesh generation parameters (rescaleFactor conversely is only for output and
affects only output of vtk and CARP) and the output section sets the output
directory, name and formats (medit, carp, vtk).

The labels of the segmentation must be whole numbers from 0 (background) to 255.
Images with 16 bit, 32 bit or floating point voxels are converted to 8 bit in
memory (the file is not changed); the program stops if a label does not fit.

## Parameters

Every parameter of the data file can also be given on the command line as `section/key=value`. The command line wins over the data file, and the data file over the defaults. So the data file is optional:

```sh
./meshtools3d segmentation/seg_dir=data segmentation/seg_name=heart.inr meshing/cell_size=0.8 output/out_carp=1
```

The flags `-seg_dir`, `-seg_name`, `-mesh_dir`, `-mesh_name`, `-out_dir`, `-out_name` still work, and win over `section/key=value`.

## Thin walls

If a wall is thinner than the elements, the mesh can have holes there, also when the segmentation has none.
Two options of the `[meshing]` section make the elements smaller only where the wall is thin (in the same units as the image):

```sh
./meshtools3d -f data meshing/thin_wall_thickness=1 meshing/thin_wall_size=0.4
```

* `thin_wall_thickness`: walls thinner than this value get smaller elements; 0 (default) = off. The thickness is measured on the segmentation, with all the labels together, and it is accurate to about one voxel.
* `thin_wall_size`: facet and cell size in these walls. A size of 0.8 times the thinnest wall closed all the holes in `examples/thinWall`, a hollow sphere with a wall from 3 to 0.5 mm. With `mesh_from_segmentation = 0` the surface follows the voxel steps, and 0.6 times was needed.

## Initial points

CGAL starts the meshing from a few points on the surface. By default it finds them along segments from the centre of the domain: if the centre is outside the object (for example a bent pipe), it can find none, and the mesh is empty. Then meshtools3d meshes again, with initial points in each connected region of the image, and prints a warning.

* `meshing/initial_points_per_region = 0` (default): as above.
* `meshing/initial_points_per_region = 1`: always use initial points in each region.
* `meshing/initial_points_min_voxels = 100` (default): regions with fewer voxels (for example stray voxels) get no initial points.

The initial points in each region come from meshtools3d's own generator: from a few voxels of each region it shoots short segments, along the axes, to the faces of the region's box, and puts a point where each one crosses the surface. CGAL's own generator for this (`Construct_initial_points_labeled_image`) also puts points in single voxels: on three real hearts it gave up to 468 tetrahedra below 10 degrees, against 0 to 18 with the default points or with meshtools3d's generator.

Both work only with `mesh_from_segmentation = 1`.

## Mesh optimisation options

After the refinement, meshtools3d runs four CGAL optimisers, in this order: odt, lloyd, perturb, exude.
They are controlled by the `[optimisation]` section of the data file (see `data-template`; the values there are the defaults).
Each key can also be given on the command line as `section/key=value`; the command line wins over the data file:

```sh
./meshtools3d -f data optimisation/odt_max_iterations=10 optimisation/exude_sliver_bound=12
```

* `odt`, `lloyd`, `perturb`, `exude`: 1 = run, 0 = skip.
* `*_max_iterations` (odt, lloyd) and `*_sliver_bound` (perturb, exude, in degrees): deterministic limits; 0 = no limit. The defaults are `odt_max_iterations = 5`, `lloyd_max_iterations = 5`, `exude_sliver_bound = 15` and `perturb_sliver_bound = 0`: on real hearts they make the code much faster, with nearly the same mesh quality. Set them all to 0 to run every optimiser to convergence.
* `*_time_limit` (seconds, wall clock): 0 = no limit. If a time limit is reached, the mesh may differ from run to run, and a warning is printed.

With sequential meshing (the default, see "Parallel run with TBB library") and no time limits, the same input gives the same mesh.
The log reports the wall time of each phase (`[TIMER]` lines) and the mesh quality after each optimiser (`[QUALITY]` lines: minimum and maximum dihedral angle, number of tetrahedra below 5, 10 and 15 degrees).

## Parallel run with TBB library

If Intel TBB library is installed, the code is linked with TBB. TBB is a shared memory library, similar to OpenMP but more effcient. In this code the default number of core is setted to 1:
this to avoid to take all the cores found by the library if no number of core is specified. The implementation of this code will check that the environment variable 'TBB_NUM_THREADS' is
defined; for using for example 4 cores, on a shell window type:

```sh
  export TBB_NUM_THREADS = 4
```

Remark: TBB_NUM_THREADS is NOT a environment variable of TBB; it will affects only meshtools3d code

The mesh generation is sequential by default, also when the code is linked with TBB. To mesh in parallel, set `parallel = 1` in the `[meshing]` section, or on the command line:

```sh
TBB_NUM_THREADS=4 ./meshtools3d -f data meshing/parallel=1
```

* `parallel = 0` (default): the same input gives the same mesh.
* `parallel = 1`: the mesh changes from run to run, even with one thread. Without TBB this option is ignored, with a warning.

With CGAL 6.2.1, 80 parallel runs (8 threads, a synthetic example and a heart) did not crash or hang. But in thin walls a parallel mesh can have a hole: in 9 of 40 parallel runs of `examples/thinWall` (against 1 of 24 with v1.2.0). Sequential meshing does not have this problem; use it when walls are thin. At the end of meshing, meshtools3d prints the number of closed surfaces, pinch vertices, surface pinch vertices (two surfaces, or two parts of one, that touch at a point while the solid around it is connected), non-manifold and open edges, with a warning if there are defects: compare the number of surfaces with the segmentation. With `meshing/fix_pinches=1` meshtools3d removes the few tetrahedra that make pinches (the solid touching itself at a point or an edge), and checks again; holes in thin walls cannot be fixed in this way. By default the check takes all the tetrahedra as one solid. With `meshing/topology_tags=2,103` it takes only these labels (for example without the blood pools), as the pipeline checks do; then a group of tetrahedra next to a label that is not checked gets that label (no hole is left), and a group on the outer surface is removed. At a surface pinch, the tetrahedra out of the solid around the vertex (for example a blood pool) get the label of the solid next to them, so that the wall separates the two sides; a surface pinch with the void (outside the mesh) on both sides is only reported. The log also prints the genus of each closed surface (0 for a sphere, 1 for a surface with one tunnel). To make a pipeline stop on a wrong topology, set `meshing/expected_solids`, `meshing/expected_surfaces` and `meshing/expected_genus` (-1, the default, means no check). If the mesh does not match, meshtools3d still writes all the outputs, prints one line `TOPOLOGY CHECK FAILED: ...` on stderr, and exits with code 2 (code 1 means an error, for example no mesh). For example, `meshing/expected_surfaces=3 meshing/expected_genus=0` catches two surfaces merged through a hole and a tunnel. With CGAL older than 5.0.3 (meshtools3d v1.2.0 and older) `parallel = 1` is experimental: the parallel optimisers of these versions miss some locks ([CGAL PR 4795](https://github.com/CGAL/cgal/pull/4795)), so a run can, rarely, crash or hang.

The Laplace solver always uses TBB if it is available. Its result, and so the thickness, can change by rounding from run to run, also when the mesh is the same; a few thickness points can be sensitive to this.

## Notes
* To compile without TBB, also when it is installed: `cmake -DCMAKE_DISABLE_FIND_PACKAGE_TBB=ON ...`
* Debug version: `cmake -DCMAKE_BUILD_TYPE=Debug ...`. To use valgrind, also add `-DCGAL_DISABLE_ROUNDING_MATH_CHECK=ON` (valgrind does not support the rounding modes that CGAL checks; see https://github.com/openscad/openscad/issues/1340 for a similar problem)

## Branches and releases

* `main`: stable code. Each release is tagged `vX.Y.Z`.
* `develop`: integration branch for new work.
* New work goes on `feature/<name>` or `hotfix/<name>` branches, created from `develop`.

## Continuous integration

Every push and pull request to `main` and `develop` runs [cppcheck](https://cppcheck.sourceforge.io/) static analysis on the sources (`.github/workflows/cppcheck.yml`). The job fails on error-level findings; other findings are reported in the log.

They also run `.github/workflows/build.yml`: it builds the `Dockerfile`, and builds natively on macOS (Intel and Apple Silicon, `ci/build_macos.sh`) and Windows (`ci/build_windows.sh`); each build runs `tests/run_tests.sh` on the synthetic examples. A push or pull request to `develop` builds Linux only; `release/X.Y.Z` branches, `main`, tags and "Run workflow" (Actions page, any branch) build all of them. To run the tests on your own build:

```sh
tests/run_tests.sh ./meshtools3d
```

For a tag `vX.Y.Z` the same workflow makes a draft GitHub release, with the Linux, macOS and Windows executables and the text of `RELEASE_NOTES.md`, and uploads the image to Docker Hub. Update `RELEASE_NOTES.md` before each release. Push `main`, `develop` and the tag together (`git push --atomic origin main develop vX.Y.Z`): the pushes of `main` and `develop` then skip the build, because the build of the tag tests the same commit.

## TO DO

* implement output for .mesh file also in Mesh class (could be useful?)
* implement output also for triangles (boundary elements)

## License
meshtools3d is free software, released under the GNU General Public License, version 3 or (at your option) any later version (`GPL-3.0-or-later`). See the `LICENSE` file.

## What's new

12 may 2015

* added a class "Chrono" for time profiling
* binary output for vtk (with correct endianess)

21 May 2015

* Laplace Solver for evaluating armonic extension
* Mesh class can evaluate Tetra and Tria centroids
* Laplace solver can evaluate Tetra Gradients for post-processing
* vtk visualize also output regions
* added a routine to write Laplace solution in a VTK file

22 May 2015

* added some examples
* added a routine to the thickness in a VTK file

11 Aug 2015

* Added parallel run facilities

27 Oct 2016

* deleted some variables when no longer needed to free memory before the evaluation of the potential
* implemented a class for read and handle .inr files
* implemented a search tree to localise boundary triangles within a specified bounding box
* implemented some CGAL extensions to use wrap the segmentation in a function that tells if a point is within the segmented domain or not
* created a new mode for mesh switching off segmentation labels during meshing and then labeling triangles only
* created a new example (sphereMultilabel) for meshing and then re-labeling

Dec 2019

* Created Dockerfile to create a docker image for `meshtools3d` to be used via docker (no compilation required)

Oct 2021

* Sources reorganised in `m3d/include`, `m3d/src` (library `m3d`) and `applications/`
* User can change the meshing algorithm and set the mesh name and directory
* Docker container detects the available cores for TBB parallelisation

Dec 2026

* Branches renamed: `master` to `main`, `development` to `develop`
* Added cppcheck static analysis on GitHub Actions
* Added `.dockerignore`
* Bug fixes: out-of-bounds access in `ThicknessEvaluation::Nz()`, uninitialised members in `Mesh` and `MeshInfo`, bad-element count printed 4 times too high

v1.1.0 (Dec 2026)

* New default mesh optimisation settings: odt and lloyd stop after 5 iterations, exude stops at a sliver bound of 15 degrees. Meshing is faster, but **the default meshes differ from v1.0.0** (see "Mesh optimisation options")
* New `[optimisation]` section in the data file; its keys can also be given on the command line
* The same input gives the same mesh when the code runs without TBB and without time limits
* The log reports the wall-clock time of each phase and the mesh quality after each optimiser

v1.2.0 (Dec 2026)

* See `RELEASE_NOTES.md`. Main points: images that are not 8 bit are read correctly, `facet_distance` can be below 1, sequential meshing is the default, Linux executable and Docker image

v2.0.0 (Dec 2026)

* See `RELEASE_NOTES.md`. Main points: CGAL 6.2.1 (the meshes differ from v1.2.0), topology check at the end of meshing, `fix_pinches` and `topology_tags`, initial points per region, macOS and Windows executables

v2.1.0 (Dec 2026)

* See the release notes on GitHub. Main points: surface pinch vertices (found and, with `fix_pinches`, fixed), surfaces grouped by edges, genus of each surface, `expected_solids`, `expected_surfaces` and `expected_genus` (exit code 2 if the mesh does not match)

v2.1.1 (Dec 2026)

* Docker image build: downloads retry and use mirror servers; the program and the meshes are the same as v2.1.0
* Release notes: the v2.0.0 speed-up was measured with the default optimiser limits
