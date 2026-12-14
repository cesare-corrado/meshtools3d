This is the last version based on CGAL 4.8.2. It fixes several errors, so **some meshes differ from v1.1.0**.

## Please check your meshes

* **Images that are not 8 bit** were misread without any message when `mesh_from_segmentation = 1`, and gave a wrong mesh. v1.0.0 has the same reading code as v1.1.0. If your segmentation has 16 bit, 32 bit or floating point voxels, mesh it again. 8 bit images are not affected.
* **`facet_distance` and `facet_angle`** were cut to whole numbers: for example 0.5 became 0, which turns the criterion off. Real numbers are now used, so these meshes change. Whole numbers give the same mesh as before.
* **Sequential meshing is now the default**, so the same input gives the same mesh. To use more cores, set `meshing/parallel=1` and `TBB_NUM_THREADS`.

## New

* Linux executable on this page and Docker image `ccorrado14/meshtools3d`: no need to compile.
* Smaller elements only where the wall is thin: `meshing/thin_wall_thickness` and `meshing/thin_wall_size`.
* Every parameter can be given on the command line as `section/key=value`; the data file is optional.
* `output/out_lon=0`: do not write the `.lon` file.
* VTK files have the label of each element in the cell field `elemTag`.
* License: GPL-3.0-or-later.

## Faster

* Conversion and text output of the mesh: 4 s instead of 49 s on a heart with 6.4 million tetrahedra.
* Faster boundary extraction and region labelling.

## Fixed

* Binary CARP files (`.bpts`, `.belem`, `.blon`) could not be read by other programs; they now have the format of openCARP and meshtool.
* VTK vector fields.
* `mesh_from_segmentation = 0`: slow on whole hearts, crashes and skipped regions.
* Parallel meshing: helper points far from the mesh were written in the `.mesh` file.
* A file that is not written completely (for example, disk full) now stops the program with an error.
* A mesh with flat tetrahedra now gives a clear error in the Laplace solver.

## Known limits

* `meshing/parallel=1` is experimental: the mesh changes from run to run, and a run can, rarely, crash or hang because of errors in CGAL 4.8.2.

## Download

```sh
tar xzf meshtools3d-1.2.0-linux-x86_64.tar.gz
./meshtools3d-1.2.0-linux-x86_64/meshtools3d --version
```

Keep the folder `lib` next to the program. The `.sha256` file is the checksum of the archive.
With Docker: `docker pull ccorrado14/meshtools3d:1.2.0`
