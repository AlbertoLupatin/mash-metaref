# Mash for MetaRef

This build is based on Mash v2.3. It uses an inverted index for `mash dist`,
loads sketch headers concurrently, and formats distance tables in worker threads.
Set `MASH_DIST_NO_INDEX=1` to use the original pairwise comparison path.

See [INSTALL.txt](INSTALL.txt) for the upstream build instructions. To use the
MetaRef Linux build recipe in a Conda environment with GNU C and C++ compilers,
Make, Cap'n Proto 1.0, GSL, CBLAS and zlib installed, activate the environment and run:

```sh
make -f Makefile.metaref -j 8 mash CC=cc CXX=c++
./mash --version
```

The production binary rebuilt with this recipe had SHA-256
`2d9622f9b3600dc76a593d3fa9f1b255f79d7d48cefeca6e8bdbfdc3b17e58fc`.

Mash is normally distributed as a dependency-free binary for Linux or OSX (see
https://github.com/marbl/Mash/releases). This source distribution is intended
for other operating systems or for development. Mash requires c++14 to build,
which is available in and GCC >= 5 and XCode >= 6.

See http://mash.readthedocs.org for more information.
