# GPU decoding of Zarr v3 zstd chunks (nvcomp batched zstd)

A small, self-contained proof-of-concept: decode the compressed inner chunks of a
[Zarr v3](https://zarr-specs.readthedocs.io/en/latest/v3/core/index.html) sharded array on the
GPU with the [nvcomp](https://github.com/NVIDIA/nvcomp) batched zstd decompressor, and measure
the throughput against a CPU (numcodecs/zstd) decode.

**Key observation:** a Zarr v3 array written with the `zstd` codec stores one *standard zstd
frame* per inner chunk. nvcomp's batched decompressor consumes these frames **as-is** — no
re-encoding of the store, no special codec, no change to the data pipeline is needed to decode
an existing Zarr store on the GPU.

This folder is a standalone benchmark (not wired into the MPTRAC sources). It was distilled
from the Zarr v3 reading path of *TracSimu v2.0-beta*
(<https://github.com/gxuzhanhong-netizen/tracsimu>), a MPTRAC-derived Lagrangian transport
code, and is shared here in case the GPU-zstd path is useful for other Zarr-based meteo data
workflows around MPTRAC.

## Contents

| file | purpose |
|---|---|
| `decode_bench.cu` | CUDA/nvcomp benchmark: uploads the compressed chunk payload, launches `nvcompBatchedZstdDecompressAsync` in batches on two alternating streams (each with its own temp workspace), copies the result back, compares it byte-by-byte with the CPU decode and prints one JSON object |
| `gpu_zarr_bench.py` | Python driver: reads one shard object of a Zarr v3 sharded array straight from `zarr.json` + the shard's trailing `sharding_indexed` index, writes `chunks.txt` / `payload.bin` / `expected.bin`, times a single-threaded CPU zstd decode, then runs `decode_bench` for a list of batch sizes and checks `bit_equal` |
| `Makefile` | builds `decode_bench` |
| `results/rtx3070_10d_T.json` | the raw result JSON of the measurement table below |

## Requirements

- CUDA toolkit 12.x and a CUDA-capable GPU (tested: CUDA 12.6, NVIDIA GeForce RTX 3070 8 GB, driver 580.95.05)
- nvcomp 5.x (`libnvcomp`, `libnvcomp-dev`; tested 5.0.0.6 — e.g. `conda install -c conda-forge libnvcomp libnvcomp-dev`)
- Python 3 with `numpy` and `numcodecs` (the zstd codec zarr itself uses; tested numcodecs 0.13.1)

No other dependency: `gpu_zarr_bench.py` parses the Zarr v3 metadata and shard index itself.

## Build

```bash
make NVCC=/usr/local/cuda-12.6/bin/nvcc \
     NVCOMP_INC=$CONDA_PREFIX/include \
     NVCOMP_LIB=$CONDA_PREFIX/lib
```

or directly:

```bash
nvcc -O3 -std=c++17 -I$NVCOMP_INC decode_bench.cu -o decode_bench \
     -L$NVCOMP_LIB -lnvcomp -lcudart -Xlinker -rpath,$NVCOMP_LIB
```

(`-Xlinker -rpath,...` is optional; without it, set `LD_LIBRARY_PATH=$NVCOMP_LIB` at run time.)

## Run

```bash
python3 gpu_zarr_bench.py \
    --store /path/to/zarr_store --variable T --shard 0 \
    --exe ./decode_bench --batch 32,64,128,256,512 --iters 5 \
    --json results/rtx3070_10d_T.json
```

The driver picks the largest shard object of `<store>/<variable>/c/...` (`--shard 0`), reads
its inner chunks through the `sharding_indexed` index (`16 * prod(chunks_per_shard)` bytes at
the end of the shard object, plus the crc32c trailer), keeps the full-size chunks up to
`--max-mb` (default 512 MB uncompressed) and writes three flat files into `--workdir`:

```
chunks.txt     <comp_offset> <comp_bytes> <uncompressed_bytes>   (one line per chunk)
payload.bin    concatenated compressed inner chunks (zstd frames)
expected.bin   concatenated CPU (numcodecs/zstd) reference decode
```

Then `decode_bench` is called for every batch size and the GPU output is verified byte-for-byte
against `expected.bin` (`bit_equal`, `diff_chunks`, `size_mismatch`, `launch_failures`).

`decode_bench` can also be used directly on any such three files, independent of Zarr:

```bash
./decode_bench --meta chunks.txt --payload payload.bin --expected expected.bin --batch 512 --iters 5
```

Useful options: `--prepare-only` (only build the payload files), `--shard-path` (explicit shard
object), `--max-mb`.

## Results

Test array: variable `T` of a Zarr v3 sharded store (`float32`, shape `[1, 37, 721, 1440]`,
inner chunk `1x37x16x16`, `46x90 = 4140` chunks per shard). Payload: 4140 chunks,
156.9 MB uncompressed / 120.8 MB compressed (ratio 0.77, mean 37.9 KB uncompressed and 29.2 KB
compressed per chunk). GPU: RTX 3070 8 GB. `iters=5`, best iteration. Full JSON:
`results/rtx3070_10d_T.json`.

| batch | decode GB/s | e2e GB/s (incl. D2H) | D2H ms | temp workspace MB | bit_equal | speedup vs CPU |
|---:|---:|---:|---:|---:|---|---:|
| 32 | 1.066 | 0.985 | 12.15 | 3.68 | true | 1.33x |
| 64 | 1.942 | 1.688 | 12.17 | 7.36 | true | 2.42x |
| 128 | 3.596 | 2.802 | 12.36 | 14.72 | true | 4.48x |
| 256 | 6.227 | 4.235 | 11.85 | 29.44 | true | 7.76x |
| 512 | 10.031 | 5.697 | 11.90 | 58.89 | true | 12.51x |

CPU reference: single-threaded `numcodecs.zstd` decode, 0.80-0.95 GB/s over repeated runs
(0.802 GB/s in the run above). All batch sizes are bit-identical to the CPU decode
(`diff_chunks = 0`, `launch_failures = 0`).

## Notes

- **Throughput scales almost linearly with batch size** (1.07 -> 10.03 GB/s from batch 32 to
  512): at small batch the per-chunk host-side / launch overhead dominates, not the zstd
  decode itself. Batching plus two alternating CUDA streams is what makes the GPU path pay off.
- **Each stream needs its own temporary workspace.** Two streams alternating batches must not
  share one temp buffer (the results get interleaved); the benchmark allocates
  `2 * temp_bytes` (one per stream).
- **`e2e_gb_s`** includes the device-to-host copy of the whole decoded frame (~12 ms for
  157 MB here, i.e. ~13 GB/s PCIe); it is the number that matters if the decoded data has to
  come back to the host. `decode_gb_s` is the pure GPU decode time.
- **`temp_mb`** is the nvcomp temp workspace per stream (reported by
  `nvcompBatchedZstdDecompressGetTempSizeAsync`), 3.68 MB at batch 32 up to 58.89 MB at 512.
- Assumptions of the driver: Zarr v3, `sharding_indexed` with `index_location = end`, inner
  chunks compressed with `zstd` (+ optional `bytes`/`crc32c`), i.e. the layout written by
  zarr-python v3 with `shards=` and `compressors=Zstd()`. Non-full boundary chunks are skipped
  (none in the data above); the index codec `crc32c` trailer is accounted for but not verified.
- This is a micro-benchmark on one frame-sized payload, not an integrated Zarr reader; it does
  not claim end-to-end speedups for MPTRAC I/O.