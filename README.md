# SURF: Substring Filtered Approximate Nearest Neighbor Search

## Requirements

- Linux
- GCC/G++ with C++17 support
- OpenMP and pthread support

## Build

```bash
chmod +x build.sh
./build.sh
```

The binaries are generated in `bin/`. Set `NATIVE=0` for a more portable CPU build:

```bash
NATIVE=0 ./build.sh
```

## Input format

A dataset directory must contain:

- `base.fvecs`: base vectors in fvecs format.
- `base.txt`: one string per vector, in exactly the same row order.

## Build an index

Build the uncompressed SURF index:

```bash
./bin/surf build-surf DATA_DIR OUTPUT.sfi 32 256 100 --threads=32
```

Arguments after the output path are `M`, `efConstruction`, and `seed`. The build metadata is written to `OUTPUT.sfi.json` by default. Use `--threads=0` for automatic thread selection.

Build ComSURF:

```bash
./bin/surf build DATA_DIR OUTPUT.sfi 200 32 256 100 0.3 --threads=32
```

The arguments are `T`, `M`, `efConstruction`, `seed`, and `alpha`.

## Run queries

`surf_benchmark` accepts a TSV job list with eight tab-separated columns:

```text
QUERY_VECS<TAB>PATTERNS<TAB>GROUND_TRUTH<TAB>OUTPUT_JSON<TAB>K<TAB>EF<TAB>LIMIT<TAB>REPEATS
```

Run a single query workload:

```bash
./bin/surf_benchmark DATA_DIR OUTPUT.sfi queries.fvecs patterns.txt groundtruth.ivecs result.json 10 200
```

Or run multiple configurations in one process:

```bash
./bin/surf_benchmark --batch DATA_DIR OUTPUT.sfi jobs.tsv
```

All query input paths in the TSV are interpreted relative to the current working directory. `LIMIT=0` uses all queries; `REPEATS` controls the number of timed repetitions.

## Complete example

Assuming `./data/demo/` contains `base.fvecs` and `base.txt`, and the query files are in `./data/demo/queries/`:

```bash
./build.sh
./bin/surf build-surf ./data/demo ./data/demo/surf.sfi 32 256 100 --threads=32
./bin/surf_benchmark ./data/demo ./data/demo/surf.sfi \
  ./data/demo/queries/query.fvecs \
  ./data/demo/queries/patterns.txt \
  ./data/demo/queries/groundtruth.ivecs \
  ./data/demo/result.json 10 200
```
