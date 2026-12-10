# Mash for MetaRef

This version of [Mash 2.3](https://github.com/marbl/Mash/tree/v2.3) speeds up the genome sketch comparisons used by [MetaRefSGB](https://github.com/SegataLab/MetaRefSGB-code). The production source is pinned at [`metaref-v2.3`](https://github.com/AlbertoLupatin/mash-metaref/tree/metaref-v2.3).

## What changed

- `mash dist` uses an inverted index of reference sketch hashes to avoid merging every pair of sketches. Distance and p-value calculations are unchanged.
- Sketch headers are read concurrently, sketches are moved into memory without deep copies, and worker threads format distance tables.

Set `MASH_DIST_NO_INDEX=1` to use the original pairwise comparison path. Set `MASH_LOAD_THREADS` to control how many threads read sketch headers (default 16).

## Build and run

The Linux build recipe expects an active Conda environment with GNU C and C++ compilers, Make, Cap’n Proto 1.0, GSL, CBLAS, and zlib. For other environments, see the [upstream build instructions](INSTALL.txt).

```sh
git clone --branch metaref-v2.3 https://github.com/AlbertoLupatin/mash-metaref.git
cd mash-metaref
make -f Makefile.metaref -j 8 mash CC=cc CXX=c++
./mash --version
```

```sh
./mash sketch -o references reference1.fna reference2.fna
./mash dist -p 8 references.msh query.fna
```

## Documentation and citation

See the [Mash manual](https://mash.readthedocs.io/) for commands and output formats and [LICENSE.txt](LICENSE.txt) for licensing terms.

Ondov et al. (2016). *Mash: fast genome and metagenome distance estimation using MinHash*. Genome Biology. [Paper](https://doi.org/10.1186/s13059-016-0997-x)
