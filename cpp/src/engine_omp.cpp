#include <omp.h>

#include "engine.hpp"

namespace {

class OmpEngine : public Engine {
 public:
  explicit OmpEngine(const Ctx& c) : C(c) {}

  void advance(long step0, long count) override {
    const long n = C.n;
    for (long k = 1; k <= count; ++k) {
      const real t = real((step0 + k) * (double)C.dt);
#pragma omp parallel
      {
#pragma omp for schedule(static)
        for (long i = 0; i < n; ++i) kick_drift(C, i, t);
        // The cost per node differs between the rule and the standard scheme: dynamic schedule.
        if (C.lps) {
#pragma omp for schedule(dynamic, 512)
          for (long i = 0; i < n; ++i) lps_theta(C, i);
#pragma omp for schedule(dynamic, 4096)
          for (long i = 0; i < n; ++i) mirror(C, i);
#pragma omp for schedule(dynamic, 512)
          for (long i = 0; i < n; ++i) lps_force(C, i);
        } else {
#pragma omp for schedule(dynamic, 512)
          for (long i = 0; i < n; ++i) bb_force(C, i);
#pragma omp for schedule(dynamic, 4096)
          for (long i = 0; i < n; ++i) mirror(C, i);
        }
      }
    }
  }

  void to_host() override {}  // the context already points to the host arrays

  std::string name() const override { return "CPU, OpenMP, " + std::to_string(omp_get_max_threads()) + " threads"; }

 private:
  Ctx C;
};

}  // namespace

std::unique_ptr<Engine> make_omp_engine(const Ctx& host) { return std::make_unique<OmpEngine>(host); }
