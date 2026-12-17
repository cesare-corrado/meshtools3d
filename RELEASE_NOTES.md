This is a maintenance release. **The program and the meshes are the same as in v2.1.0.** See the v2.1.0 release notes for the topology check and the expected-topology options.

## Changed

* Docker image build: the downloads of GMP, MPFR, Boost, TBB and CGAL retry 3 times, and GMP and MPFR also come from mirror servers. A timeout on ftp.gnu.org had stopped a build. The image contents are the same (the checksums did not change).

## Correction to the v2.0.0 release notes

v2.0.0 said that meshing is "12 to 27 % faster" than v1.2.0. That was measured with the default optimiser limits (`odt_max_iterations = 5`, `lloyd_max_iterations = 5`, `exude_sliver_bound = 15`, the defaults since v1.1.0) in both versions. With every optimiser run to convergence (all limits 0), one test on a loaded machine found v2 17 to 20 % slower than an older build; this is not confirmed. On 4 hearts, with the defaults, v2.0.0 was 43 to 46 % faster than a 2023 build without the limits, and used 26 to 28 % more memory.

## Download

Linux:

```sh
tar xzf meshtools3d-2.1.1-linux-x86_64.tar.gz
./meshtools3d-2.1.1-linux-x86_64/meshtools3d --version
```

Keep the folder `lib` next to the program.

macOS: `meshtools3d-2.1.1-macos-x86_64.tar.gz` (Intel) or `meshtools3d-2.1.1-macos-arm64.tar.gz` (Apple Silicon), then as on Linux. If macOS blocks the program (it is not signed), run `xattr -d com.apple.quarantine meshtools3d` in its folder.

Windows: extract `meshtools3d-2.1.1-windows-x86_64.zip` and run `meshtools3d.exe -f data` in a terminal.

The `.sha256` file of each archive is its checksum.
With Docker: `docker pull ccorrado14/meshtools3d:2.1.1`
