// Time stepping on the CPU (OpenMP) or on the GPU (CUDA).
#pragma once

#include <memory>
#include <string>

#include "kernels.hpp"

class Engine {
 public:
  virtual ~Engine() = default;
  // Steps step0 + 1 ... step0 + count; the time after step k is k * dt.
  virtual void advance(long step0, long count) = 0;
  // Copies the bond states and node fields back into the host arrays of the context.
  virtual void to_host() = 0;
  virtual std::string name() const = 0;
};

std::unique_ptr<Engine> make_omp_engine(const Ctx& host);
#ifdef PD_WITH_CUDA
std::unique_ptr<Engine> make_cuda_engine(const Ctx& host, int device);
#endif
