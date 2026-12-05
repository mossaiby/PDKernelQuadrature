// Common definitions of the PD codes (CPU with OpenMP, optional CUDA).
//
// M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
// three-dimensional peridynamics (supplementary code).
#pragma once

#include <cmath>
#include <cstdint>

#if defined(__CUDACC__)
#define PD_HD __host__ __device__ __forceinline__
#else
#define PD_HD inline
#endif

// Floating-point type of the fracture solver. Double by default; configure with -DPD_SINGLE=ON
// for single precision (about twice as fast on a GeForce GPU, whose FP64 rate is 1/64 of FP32).
#ifdef PD_SINGLE
using real = float;
#else
using real = double;
#endif

constexpr double PI = 3.14159265358979323846;

// Bond states, one byte per bond and node.
enum : uint8_t { BOND_INTACT = 0, BOND_BROKEN = 1, BOND_ABSENT = 2 };

// Integration scheme of a node.
enum : uint8_t { MODE_STANDARD = 0, MODE_RULE = 1 };

PD_HD real pd_sqrt(real x) {
#if defined(__CUDA_ARCH__)
  return sqrt(x);
#else
  return std::sqrt(x);
#endif
}

// Relaxed atomic access to a byte shared between threads (bond states, node modes). The values
// only ever go one way (intact -> broken, rule -> standard), so the order of the writes does not
// matter; the atomics only make the concurrent access well defined.
PD_HD void store_relaxed(uint8_t* p, uint8_t v) {
#if defined(__CUDA_ARCH__)
  *reinterpret_cast<volatile uint8_t*>(p) = v;
#else
  __atomic_store_n(p, v, __ATOMIC_RELAXED);
#endif
}

PD_HD uint8_t load_relaxed(const uint8_t* p) {
#if defined(__CUDA_ARCH__)
  return *reinterpret_cast<const volatile uint8_t*>(p);
#else
  return __atomic_load_n(p, __ATOMIC_RELAXED);
#endif
}
