// GPU time stepping: the kernels of kernels.hpp, one thread per node.
//
// The bond states are stored offset-major on the GPU (st[s * n + i]), so that the threads of a
// warp, which handle consecutive nodes, read consecutive bytes. The host keeps them node-major.
#include <cuda_runtime.h>

#include <cstdio>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "engine.hpp"

#define CUDA_CHECK(x)                                                                     \
  do {                                                                                    \
    cudaError_t err_ = (x);                                                               \
    if (err_ != cudaSuccess)                                                              \
      throw std::runtime_error(std::string("CUDA: ") + cudaGetErrorString(err_) + " at " + \
                               __FILE__ + ":" + std::to_string(__LINE__));                \
  } while (0)

namespace {

constexpr int BLOCK = 128;

__global__ void k_kick_drift(Ctx C, real t) {
  long i = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (i < C.n) kick_drift(C, i, t);
}
__global__ void k_bb_force(Ctx C) {
  long i = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (i < C.n) bb_force(C, i);
}
__global__ void k_lps_theta(Ctx C) {
  long i = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (i < C.n) lps_theta(C, i);
}
__global__ void k_lps_force(Ctx C) {
  long i = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (i < C.n) lps_force(C, i);
}
__global__ void k_mirror(Ctx C) {
  long i = blockIdx.x * (long)blockDim.x + threadIdx.x;
  if (i < C.n) mirror(C, i);
}

class CudaEngine : public Engine {
 public:
  CudaEngine(const Ctx& host, int device) : H(host), D(host) {
    CUDA_CHECK(cudaSetDevice(device));
    cudaDeviceProp p;
    CUDA_CHECK(cudaGetDeviceProperties(&p, device));
    gpu = p.name;
    const long n = H.n, ns = H.ns;
    D.s_lin = upload(H.s_lin, ns);
    D.s_mirror = upload(H.s_mirror, ns);
    D.s_ex = upload(H.s_ex, ns), D.s_ey = upload(H.s_ey, ns), D.s_ez = upload(H.s_ez, ns);
    D.s_xi = upload(H.s_xi, ns), D.s_om = upload(H.s_om, ns);
    D.s_wstd = upload(H.s_wstd, ns), D.s_wrule = upload(H.s_wrule, ns);
    D.ux = upload(H.ux, n), D.uy = upload(H.uy, n), D.uz = upload(H.uz, n);
    D.vx = upload(H.vx, n), D.vy = upload(H.vy, n), D.vz = upload(H.vz, n);
    D.ax = upload(H.ax, n), D.ay = upload(H.ay, n), D.az = upload(H.az, n);
    D.theta = upload(H.theta, n), D.qinv = upload(H.qinv, n), D.qstd_inv = upload(H.qstd_inv, n);
    D.mode = upload(H.mode, n), D.mode_next = upload(H.mode_next, n), D.broke = upload(H.broke, n);
    D.tag = upload(H.tag, n);
    // Bond states, transposed.
    std::vector<uint8_t> t((size_t)n * ns);
#pragma omp parallel for
    for (long i = 0; i < n; ++i)
      for (long s = 0; s < ns; ++s) t[s * n + i] = H.st[i * H.st_i + s * H.st_s];
    D.st = upload(t.data(), t.size());
    D.st_i = 1, D.st_s = n;
  }

  ~CudaEngine() override {
    for (void* p : buffers) cudaFree(p);
  }

  void advance(long step0, long count) override {
    const unsigned grid = (unsigned)((D.n + BLOCK - 1) / BLOCK);
    for (long k = 1; k <= count; ++k) {
      const real t = real((step0 + k) * (double)D.dt);
      k_kick_drift<<<grid, BLOCK>>>(D, t);
      if (D.lps) {
        k_lps_theta<<<grid, BLOCK>>>(D);
        k_mirror<<<grid, BLOCK>>>(D);
        k_lps_force<<<grid, BLOCK>>>(D);
      } else {
        k_bb_force<<<grid, BLOCK>>>(D);
        k_mirror<<<grid, BLOCK>>>(D);
      }
    }
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());
  }

  void to_host() override {
    const long n = H.n, ns = H.ns;
    // Explicit array: nvcc 11.x cannot deduce a braced list of pairs in a range-for.
    const std::pair<real*, real*> fields[] = {{H.ux, D.ux}, {H.uy, D.uy}, {H.uz, D.uz},
                                              {H.vx, D.vx}, {H.vy, D.vy}, {H.vz, D.vz},
                                              {H.ax, D.ax}, {H.ay, D.ay}, {H.az, D.az},
                                              {H.theta, D.theta}, {H.qinv, D.qinv}};
    for (const auto& f : fields)
      CUDA_CHECK(cudaMemcpy(f.first, f.second, n * sizeof(real), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(H.mode, D.mode, n, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(H.mode_next, D.mode_next, n, cudaMemcpyDeviceToHost));
    std::vector<uint8_t> t((size_t)n * ns);
    CUDA_CHECK(cudaMemcpy(t.data(), D.st, t.size(), cudaMemcpyDeviceToHost));
#pragma omp parallel for
    for (long i = 0; i < n; ++i)
      for (long s = 0; s < ns; ++s) H.st[i * H.st_i + s * H.st_s] = t[s * n + i];
  }

  std::string name() const override { return "GPU, CUDA, " + gpu; }

 private:
  template <class T>
  T* upload(const T* h, size_t count) {
    T* d = nullptr;
    CUDA_CHECK(cudaMalloc(&d, count * sizeof(T)));
    CUDA_CHECK(cudaMemcpy(d, h, count * sizeof(T), cudaMemcpyHostToDevice));
    buffers.push_back(d);
    return d;
  }

  Ctx H, D;
  std::string gpu;
  std::vector<void*> buffers;
};

}  // namespace

std::unique_ptr<Engine> make_cuda_engine(const Ctx& host, int device) {
  return std::make_unique<CudaEngine>(host, device);
}
