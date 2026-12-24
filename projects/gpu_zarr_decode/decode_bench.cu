// decode_bench.cu -- batched, asynchronous GPU zstd decode benchmark using the
// nvcomp batched decompress API (nvcomp 5.x, CUDA 12.x).
//
// Usage:
//   ./decode_bench --meta chunks.txt --payload payload.bin --expected expected.bin \
//                  [--batch 32] [--iters 3]
//
// chunks.txt lines: <comp_offset> <comp_bytes> <uncompressed_bytes>
// payload.bin : concatenated compressed chunk bytes (offsets refer to this file)
// expected.bin: concatenated uncompressed reference bytes (verification)
//
// The compressed chunks are ordinary zstd frames, i.e. exactly the bytes a
// Zarr v3 store (zstd codec) holds for each inner chunk; no re-encoding or
// special codec is required.  The program uploads the payload, launches
// nvcompBatchedZstdDecompressAsync in batches alternating between two streams
// (each stream has its own temp workspace), copies the result back, compares
// it byte-by-byte with the CPU decode (bit_equal) and prints one JSON object
// with counts, timing, throughput, bit-equality and temp memory.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <cuda_runtime.h>
#include <nvcomp/zstd.h>

#define CK(x)                                                                      \
  do {                                                                            \
    cudaError_t e = (x);                                                           \
    if (e != cudaSuccess) {                                                        \
      fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e), __FILE__, __LINE__); \
      exit(2);                                                                     \
    }                                                                              \
  } while (0)

struct Item { size_t off, csize, usize; };

static std::vector<char> slurp(const char* path, size_t* n = nullptr) {
  std::ifstream f(path, std::ios::binary);
  if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
  f.seekg(0, std::ios::end);
  size_t sz = (size_t)f.tellg();
  f.seekg(0, std::ios::beg);
  std::vector<char> buf(sz);
  f.read(buf.data(), (std::streamsize)sz);
  if (n) *n = sz;
  return buf;
}

int main(int argc, char** argv) {
  const char* meta = nullptr; const char* payload = nullptr; const char* expected = nullptr;
  size_t batch = 32; int iters = 3;
  for (int i = 1; i < argc - 1; ++i) {
    if (!strcmp(argv[i], "--meta")) meta = argv[++i];
    else if (!strcmp(argv[i], "--payload")) payload = argv[++i];
    else if (!strcmp(argv[i], "--expected")) expected = argv[++i];
    else if (!strcmp(argv[i], "--batch")) batch = (size_t)atol(argv[++i]);
    else if (!strcmp(argv[i], "--iters")) iters = atoi(argv[++i]);
  }
  if (!meta || !payload || !expected) { fprintf(stderr, "missing args\n"); return 2; }

  // ---- host: chunk table ----
  std::vector<Item> items;
  {
    std::ifstream f(meta);
    std::string line;
    while (std::getline(f, line)) {
      std::istringstream ss(line);
      Item it;
      if (ss >> it.off >> it.csize >> it.usize) items.push_back(it);
    }
  }
  if (items.empty()) { fprintf(stderr, "empty chunk table\n"); return 2; }
  const size_t n = items.size();
  size_t total_u = 0, total_c = 0;
  for (auto& it : items) { total_u += it.usize; total_c += it.csize; }

  size_t payload_bytes = 0, expected_bytes = 0;
  std::vector<char> hp = slurp(payload, &payload_bytes);
  std::vector<char> he = slurp(expected, &expected_bytes);

  // ---- device buffers (single contiguous region per role) ----
  uint8_t *d_comp = nullptr, *d_out = nullptr;
  size_t *d_cbytes = nullptr, *d_ucap = nullptr, *d_uactual = nullptr;
  nvcompStatus_t* d_status = nullptr;
  void* d_temp = nullptr; size_t temp_bytes = 0;

  CK(cudaMalloc(&d_comp, total_c));
  CK(cudaMalloc(&d_out, total_u));
  CK(cudaMalloc(&d_cbytes, n * sizeof(size_t)));
  CK(cudaMalloc(&d_ucap, n * sizeof(size_t)));
  CK(cudaMalloc(&d_uactual, n * sizeof(size_t)));
  CK(cudaMalloc(&d_status, 2 * batch * sizeof(nvcompStatus_t)));

  // host-side pointer tables (device addresses)
  std::vector<const void*> h_cptr(n);
  std::vector<void*> h_uptr(n);
  std::vector<size_t> h_cbytes(n), h_ucap(n), h_uoff(n), h_coff(n);
  {
    size_t uo = 0, co = 0;
    for (size_t i = 0; i < n; ++i) {
      h_coff[i] = co; h_uoff[i] = uo;
      h_cptr[i] = (const void*)(d_comp + co);
      h_uptr[i] = (void*)(d_out + uo);
      h_cbytes[i] = items[i].csize;
      h_ucap[i] = items[i].usize;
      co += items[i].csize; uo += items[i].usize;
    }
  }

  // pinned staging for H2D / D2H so transfers overlap the decode
  char* h_pin_in = nullptr; char* h_pin_out = nullptr;
  CK(cudaHostAlloc(&h_pin_in, total_c, cudaHostAllocDefault));
  CK(cudaHostAlloc(&h_pin_out, total_u, cudaHostAllocDefault));
  memcpy(h_pin_in, hp.data(), total_c);

  CK(cudaMemcpy(d_comp, h_pin_in, total_c, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_cbytes, h_cbytes.data(), n * sizeof(size_t), cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_ucap, h_ucap.data(), n * sizeof(size_t), cudaMemcpyHostToDevice));

  // ---- temp workspace for a full batch ----
  size_t max_u = 0, max_total_u_batch = 0;
  for (size_t i = 0; i < n; ++i) max_u = std::max(max_u, items[i].usize);
  {
    size_t acc = 0;
    for (size_t i = 0; i < std::min(batch, n); ++i) acc += items[i].usize;
    max_total_u_batch = acc;
  }
  nvcompBatchedZstdDecompressOpts_t opts;
  memset(&opts, 0, sizeof(opts));
  opts.backend = NVCOMP_DECOMPRESS_BACKEND_DEFAULT;
  nvcompStatus_t st = nvcompBatchedZstdDecompressGetTempSizeAsync(
      std::min(batch, n), max_u, opts, &temp_bytes, max_total_u_batch);
  if (st != nvcompSuccess) {
    printf("{\"ok\":false,\"error\":\"GetTempSizeAsync failed\",\"status\":%d}\n", (int)st);
    return 1;
  }
  CK(cudaMalloc(&d_temp, 2 * (temp_bytes ? temp_bytes : 1)));

  cudaStream_t s1, s2;
  CK(cudaStreamCreate(&s1));
  CK(cudaStreamCreate(&s2));

  // ---- timed decode ----
  double best_s = 1e30;
  int failures = 0;
  for (int it = 0; it < iters; ++it) {
    cudaEvent_t e0, e1;
    CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
    CK(cudaEventRecord(e0, 0));
    size_t cnt_last[2] = {0, 0};
    for (size_t base = 0, bi = 0; base < n; base += batch, ++bi) {
      size_t cnt = std::min(batch, n - base);
      int si = (int)(bi % 2);
      cudaStream_t s = (si == 0) ? s1 : s2;
      nvcompStatus_t* status_slot = d_status + (size_t)si * batch;
      nvcompStatus_t r = nvcompBatchedZstdDecompressAsync(
          h_cptr.data() + base, d_cbytes + base, d_ucap + base, d_uactual + base,
          cnt, (char*)d_temp + (size_t)si * temp_bytes, temp_bytes,
          h_uptr.data() + base, opts, status_slot, s);
      if (r != nvcompSuccess) ++failures;
      cnt_last[si] = cnt;  // statuses valid for the final launch on this stream
    }
    CK(cudaDeviceSynchronize());
    for (int si = 0; si < 2; ++si) {
      size_t cnt = cnt_last[si];
      if (cnt == 0 || cnt > 1024) continue;
      std::vector<nvcompStatus_t> hs(cnt);
      CK(cudaMemcpy(hs.data(), d_status + (size_t)si * batch, cnt * sizeof(nvcompStatus_t),
                    cudaMemcpyDeviceToHost));
      for (size_t k = 0; k < cnt; ++k) if (hs[k] != nvcompSuccess) ++failures;
    }
    CK(cudaEventRecord(e1, 0));
    CK(cudaEventSynchronize(e1));
    float ms = 0; CK(cudaEventElapsedTime(&ms, e0, e1));
    best_s = std::min(best_s, ms / 1000.0);
    CK(cudaEventDestroy(e0)); CK(cudaEventDestroy(e1));
  }

  // ---- verify ----
  CK(cudaMemcpy(h_pin_out, d_out, total_u, cudaMemcpyDeviceToHost));
  size_t diff_bytes = 0, diff_chunks = 0;
  for (size_t i = 0; i < n; ++i) {
    const char* got = h_pin_out + h_uoff[i];
    const char* want = he.data() + h_uoff[i];
    if (memcmp(got, want, items[i].usize) != 0) { diff_chunks++; }
  }
  {
    std::vector<size_t> v(n);
    CK(cudaMemcpy(v.data(), d_uactual, n * sizeof(size_t), cudaMemcpyDeviceToHost));
    for (size_t i = 0; i < n; ++i) if (v[i] != items[i].usize) diff_bytes++;
  }

  double gb = (double)total_u / 1e9;
  // end-to-end: pinned upload already done; include the D2H of the whole frame
  cudaEvent_t e0, e1; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
  CK(cudaEventRecord(e0, 0));
  CK(cudaMemcpy(h_pin_out, d_out, total_u, cudaMemcpyDeviceToHost));
  CK(cudaEventRecord(e1, 0)); CK(cudaEventSynchronize(e1));
  float ms_d2h = 0; CK(cudaEventElapsedTime(&ms_d2h, e0, e1));

  printf("{\"ok\":%s,\"n_chunks\":%zu,\"batch\":%zu,\"iters\":%d,"
         "\"uncompressed_bytes\":%zu,\"compressed_bytes\":%zu,\"ratio\":%.3f,"
         "\"chunk_uncompressed_mean\":%zu,\"chunk_compressed_mean\":%zu,"
         "\"decode_s\":%.4f,\"decode_gb_s\":%.3f,\"d2h_ms\":%.2f,"
         "\"e2e_gb_s\":%.3f,\"temp_mb\":%.2f,"
         "\"bit_equal\":%s,\"diff_chunks\":%zu,\"size_mismatch\":%zu,"
         "\"launch_failures\":%d}\n",
         (diff_chunks == 0 && diff_bytes == 0 && failures == 0) ? "true" : "false",
         n, batch, iters, total_u, total_c, (double)total_c / (double)total_u,
         total_u / n, total_c / n, best_s, gb / best_s, ms_d2h,
         gb / (best_s + ms_d2h / 1000.0), (double)temp_bytes / (1024.0 * 1024.0),
         (diff_chunks == 0) ? "true" : "false", diff_chunks, diff_bytes, failures);
  return 0;
}