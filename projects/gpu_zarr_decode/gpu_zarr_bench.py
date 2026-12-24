#!/usr/bin/env python3
"""gpu_zarr_bench.py -- GPU (nvcomp) zstd decoding benchmark for Zarr v3 sharded arrays.

Two stages, usually run in one go:

  1. prepare: pick one shard object of a Zarr v3 sharded array
     (``<store>/<variable>/c/...``), read its inner chunks through the
     ``sharding_indexed`` index (last ``16 * prod(chunks_per_shard)`` bytes
     + optional crc32c trailer), and write the three flat files that
     ``decode_bench`` expects:

        chunks.txt    <comp_offset> <comp_bytes> <uncompressed_bytes>
        payload.bin   concatenated compressed inner chunks (zstd frames)
        expected.bin  concatenated reference decode (CPU numcodecs/zstd)

     While doing so it times a single-threaded CPU zstd decode per chunk.

  2. bench: run the CUDA/nvcomp ``decode_bench`` for each requested batch
     size, check that the GPU output is bit-identical to the CPU decode,
     and collect throughput numbers.

The script only needs numpy and numcodecs (the same zstd codec zarr uses);
it has no dependency on any TracSimu / MPTRAC package.

Example:
  python3 gpu_zarr_bench.py --store /data/zarr/probe --variable T \
      --exe ./decode_bench --batch 32,128,512 --iters 3 --json result.json
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

MAX_U64 = (1 << 64) - 1
INDEX_ENTRY_BYTES = 16  # uint64 offset + uint64 length


# --------------------------------------------------------------------------
# Zarr v3 sharded array layout (parsed straight from zarr.json)
# --------------------------------------------------------------------------


def load_layout(store: Path, name: str) -> dict:
    """Parse the subset of a Zarr v3 ``zarr.json`` needed to read a shard."""
    meta = json.loads((store / name / "zarr.json").read_text())
    shape = tuple(int(x) for x in meta["shape"])
    outer = tuple(int(x) for x in meta["chunk_grid"]["configuration"]["chunk_shape"])
    shard_shape = None
    chunk_shape = outer
    index_codecs = []
    index_location = "end"
    for codec in meta.get("codecs") or []:
        if codec.get("name") == "sharding_indexed":
            cfg = codec.get("configuration") or {}
            shard_shape = outer
            chunk_shape = tuple(int(x) for x in cfg["chunk_shape"])
            index_codecs = list(cfg.get("index_codecs") or [])
            index_location = str(cfg.get("index_location", "end"))
            break
    if shard_shape is None:
        raise SystemExit("%s: not a sharded array (no sharding_indexed codec)" % name)
    if index_location != "end":
        raise SystemExit("%s: index_location=%r is not supported" % (name, index_location))
    counts = tuple(-(-s // c) for s, c in zip(shard_shape, chunk_shape))
    trailer = sum(4 for c in index_codecs if c.get("name") == "crc32c")
    return {
        "shape": shape,
        "dtype": np.dtype(meta.get("data_type") or meta.get("dtype")),
        "chunk_shape": chunk_shape,
        "shard_shape": shard_shape,
        "counts": counts,
        "index_entries": int(np.prod(counts)),
        "index_bytes": INDEX_ENTRY_BYTES * int(np.prod(counts)) + trailer,
        "trailer": trailer,
    }


def shard_files(store: Path, name: str) -> list:
    """All shard objects of one array, largest first (``--shard 0`` = largest)."""
    root = store / name / "c"
    out = []
    for dirpath, _dirs, files in os.walk(root):
        for f in files:
            if not f.startswith("."):
                out.append(Path(dirpath) / f)
    out.sort(key=lambda p: p.stat().st_size, reverse=True)
    return out


# --------------------------------------------------------------------------
# stage 1: shard -> payload.bin / expected.bin / chunks.txt
# --------------------------------------------------------------------------


def prepare(store: Path, name: str, shard: Path, layout: dict, max_mb: int, wd: Path) -> dict:
    from numcodecs.zstd import Zstd

    n_index = layout["index_entries"]
    idx_bytes = layout["index_bytes"]
    usize = int(np.prod(layout["chunk_shape"])) * layout["dtype"].itemsize
    budget = max_mb * 1024 * 1024
    zstd = Zstd()

    payload = bytearray()
    ref = bytearray()
    meta = []
    cpu_t = 0.0
    skipped = 0

    with open(shard, "rb") as fh:
        size = os.fstat(fh.fileno()).st_size
        if size < idx_bytes:
            raise SystemExit("shard %s is smaller than its index (%d bytes)" % (shard, idx_bytes))
        fh.seek(-idx_bytes, os.SEEK_END)
        raw_idx = fh.read(idx_bytes)
        index = np.frombuffer(
            raw_idx[: INDEX_ENTRY_BYTES * n_index], dtype="<u8"
        ).reshape(n_index, 2)

        for off, ln in index:
            off, ln = int(off), int(ln)
            if off == MAX_U64 or ln == 0:
                continue
            if len(payload) + ln > budget:
                break
            fh.seek(off)
            comp = fh.read(ln)
            t0 = time.perf_counter()
            dec = zstd.decode(comp)
            cpu_t += time.perf_counter() - t0
            dec = dec.tobytes() if hasattr(dec, "tobytes") else bytes(dec)
            if len(dec) != usize:  # partial boundary chunk -> not benchmarked
                skipped += 1
                continue
            meta.append((len(payload), ln, usize))
            payload.extend(comp)
            ref.extend(dec)

    if not meta:
        raise SystemExit("no full-size chunks collected from %s" % shard)

    wd.mkdir(parents=True, exist_ok=True)
    (wd / "payload.bin").write_bytes(bytes(payload))
    (wd / "expected.bin").write_bytes(bytes(ref))
    with open(wd / "chunks.txt", "w") as f:
        for m in meta:
            f.write("%d %d %d\n" % m)

    total_u = sum(m[2] for m in meta)
    total_c = sum(m[1] for m in meta)
    return {
        "shard": shard.name,
        "shard_path": str(shard),
        "shard_file_mb": round(size / 1e6, 2),
        "shard_index_entries": n_index,
        "n_chunks": len(meta),
        "skipped_nonfull": skipped,
        "uncompressed_bytes": total_u,
        "compressed_bytes": total_c,
        "ratio": round(total_c / total_u, 3),
        "chunk_uncompressed_mean": total_u // len(meta),
        "chunk_compressed_mean": total_c // len(meta),
        "cpu_decode_s": round(cpu_t, 3),
        "cpu_zstd_gb_s": round((total_u / 1e9) / cpu_t, 3) if cpu_t > 0 else 0.0,
    }


# --------------------------------------------------------------------------
# stage 2: run decode_bench for a list of batch sizes
# --------------------------------------------------------------------------


def run_decode_bench(exe: Path, wd: Path, batch: int, iters: int) -> dict:
    cmd = [
        str(exe),
        "--meta", str(wd / "chunks.txt"),
        "--payload", str(wd / "payload.bin"),
        "--expected", str(wd / "expected.bin"),
        "--batch", str(batch),
        "--iters", str(iters),
    ]
    cp = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if cp.returncode != 0:
        raise RuntimeError("decode_bench failed (rc=%d): %s" % (cp.returncode, cp.stderr.strip()))
    return json.loads(cp.stdout.strip().splitlines()[-1])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--store", required=True, help="Zarr v3 store directory (holds <variable>/zarr.json)")
    ap.add_argument("--variable", default="T", help="array name inside the store (default: T)")
    ap.add_argument("--shard", type=int, default=0, help="index of the shard to use, largest first (default 0)")
    ap.add_argument("--shard-path", default=None, help="explicit shard object path (overrides --shard)")
    ap.add_argument("--max-mb", type=int, default=512, help="uncompressed payload budget in MB (default 512)")
    ap.add_argument("--workdir", default="_gpu_zarr_bench", help="where payload.bin/expected.bin/chunks.txt go")
    ap.add_argument("--exe", default=None, help="path to the compiled decode_bench (default: ./decode_bench)")
    ap.add_argument("--batch", default="32,128,512", help="comma separated batch sizes (default 32,128,512)")
    ap.add_argument("--iters", type=int, default=3, help="timed iterations per batch size (default 3)")
    ap.add_argument("--json", default=None, help="write the full result JSON to this path")
    ap.add_argument("--prepare-only", action="store_true", help="only build the payload files, do not run the GPU bench")
    args = ap.parse_args()

    store = Path(args.store)
    wd = Path(args.workdir)

    layout = load_layout(store, args.variable)
    if args.shard_path:
        shard = Path(args.shard_path)
    else:
        files = shard_files(store, args.variable)
        if not files:
            raise SystemExit("no shard objects under %s" % (store / args.variable / "c"))
        shard = files[min(args.shard, len(files) - 1)]

    out = {
        "store": str(store),
        "variable": args.variable,
        "array_shape": list(layout["shape"]),
        "dtype": str(layout["dtype"]),
        "chunk_shape": list(layout["chunk_shape"]),
        "shard_shape": list(layout["shard_shape"]),
        "chunks_per_shard": list(layout["counts"]),
    }
    out.update(prepare(store, args.variable, shard, layout, args.max_mb, wd))

    exe = Path(args.exe).resolve() if args.exe else (Path(__file__).resolve().parent / "decode_bench")
    batches = [int(x) for x in args.batch.split(",") if x.strip()]

    if not args.prepare_only and exe.exists():
        runs = []
        for b in batches:
            gpu = run_decode_bench(exe, wd, b, args.iters)
            runs.append({
                "batch": b,
                "decode_s": gpu.get("decode_s"),
                "decode_gb_s": gpu.get("decode_gb_s"),
                "e2e_gb_s": gpu.get("e2e_gb_s"),
                "d2h_ms": gpu.get("d2h_ms"),
                "temp_mb": gpu.get("temp_mb"),
                "bit_equal": gpu.get("bit_equal"),
                "diff_chunks": gpu.get("diff_chunks"),
                "size_mismatch": gpu.get("size_mismatch"),
                "launch_failures": gpu.get("launch_failures"),
                "speedup_vs_cpu": round(gpu["decode_gb_s"] / max(out["cpu_zstd_gb_s"], 1e-9), 2),
            })
        out["runs"] = runs
        out["all_bit_equal"] = all(r["bit_equal"] for r in runs)
        out["ok"] = bool(out["all_bit_equal"])

        print("%-6s %12s %10s %8s %8s %9s %10s" % (
            "batch", "decode GB/s", "e2e GB/s", "d2h ms", "temp MB", "bit_equal", "vs CPU"))
        for r in runs:
            print("%-6d %12.3f %10.3f %8.2f %8.2f %9s %9.2fx" % (
                r["batch"], r["decode_gb_s"], r["e2e_gb_s"], r["d2h_ms"], r["temp_mb"],
                str(r["bit_equal"]).lower(), r["speedup_vs_cpu"]))
        print("CPU (numcodecs/zstd, single thread): %.3f GB/s  (%d chunks, %d bytes uncompressed)" % (
            out["cpu_zstd_gb_s"], out["n_chunks"], out["uncompressed_bytes"]))
    elif not args.prepare_only:
        out["ok"] = False
        out["error"] = "decode_bench not found: %s" % exe
        print(json.dumps({"ok": False, "error": out["error"]}))

    if args.json:
        Path(args.json).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "runs"}, ensure_ascii=False))
    return 0 if out.get("ok", True) else 1


if __name__ == "__main__":
    sys.exit(main())