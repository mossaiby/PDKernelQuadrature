// Examples 2-4: dynamic fracture in 3D with BB-PD (PMB) and LPS, standard scheme or quadrature rule.
//
// M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
// three-dimensional peridynamics (supplementary code).
//
// Nodes with a complete horizon use the quadrature rule of ../quadrature; nodes near surfaces and
// pre-cracks use the standard scheme (paper, eq. Beta). A node switches to the standard scheme
// for good once one of its bonds breaks. Time integration: velocity Verlet.
//
// Run with --help for the options.
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "engine.hpp"
#include "problem.hpp"

namespace {

const char* USAGE = R"(usage: pdfracture --example 2|3|4 [options]

  --example N        2: crack branching, 3: three pre-cracks, 4: two parallel pre-cracks
  --model BB|LPS     peridynamic model (default BB)
  --scheme S         standard, reduced (Q-R, the paper's runs) or full (default reduced)
  --degree 2|4       rule degree (default 4)
  --omega gauss|const  influence function (default gauss)
  --nu NU            Poisson's ratio, decimal or fraction (default 1/4; BB-PD needs 1/4); the LPS
                     rules are read from <quadrature>/nu-<NU>/ unless NU = 1/3
  --quadrature DIR   folder of the rules (default ../quadrature)
  --rule FILE        use this rule CSV instead of the one chosen from DIR
  --out PREFIX       output prefix (default results/Ex<N>-<model>-<scheme>): writes PREFIX.csv
                     (all nodes: X,Y,Z,Phi,Type), PREFIX-slice.csv (mid-thickness damage, the
                     format of paper/Figures/data/damage) and PREFIX.json (run summary)
  --no-3d            do not write PREFIX.csv
  --slice FILE       also write the mid-thickness damage to FILE
  --snapshots K      write PREFIX-slice-<step>.csv every K steps
  --progress K       print progress every K steps (default 500)
  --threads N        OpenMP threads (default: OMP_NUM_THREADS or all cores)
  --gpu [ID]         run on the GPU (build with -DPD_CUDA=ON)
  --active-only      nodes in the rule test only their nonzero-weight bonds for breaking
                     (default: all bonds of the family, so that no broken bond is missed)
  --pair-weights     weight each end's force state of a bond with the weight of its own node
                     (energy-consistent at the boundary between rule and standard nodes)
  --dx H --m M --steps N --dt T   override the example (SI units), e.g. for a quick test
  --verify           check instead of running: force density of a quadratic displacement field
                     against the Navier operator, at the nodes with a complete horizon
)";

double parse_fraction(const char* s) {
  if (const char* slash = std::strchr(s, '/')) return std::atof(std::string(s, slash).c_str()) / std::atof(slash + 1);
  return std::atof(s);
}

double seconds_since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

}  // namespace

int main(int argc, char** argv) try {
  Options o;
  std::string out, slice;
  bool write3d = true, gpu = false, verify = false;
  int gpu_id = 0;
  long snapshots = 0, progress = 500;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> const char* {
      if (i + 1 >= argc) throw std::runtime_error("missing value after " + a);
      return argv[++i];
    };
    if (a == "--example") o.example = std::atoi(next());
    else if (a == "--model") o.model = next();
    else if (a == "--scheme") o.scheme = next();
    else if (a == "--degree") o.degree = std::atoi(next());
    else if (a == "--omega") o.omega = next();
    else if (a == "--nu") o.nu = parse_fraction(next());
    else if (a == "--quadrature") o.quadrature = next();
    else if (a == "--rule") o.rule_file = next();
    else if (a == "--out") out = next();
    else if (a == "--no-3d") write3d = false;
    else if (a == "--slice") slice = next();
    else if (a == "--snapshots") snapshots = std::atol(next());
    else if (a == "--progress") progress = std::atol(next());
    else if (a == "--threads") omp_set_num_threads(std::atoi(next()));
    else if (a == "--gpu") {
      gpu = true;
      if (i + 1 < argc && argv[i + 1][0] != '-') gpu_id = std::atoi(argv[++i]);
    } else if (a == "--active-only") o.check_all = false;
    else if (a == "--pair-weights") o.pair_weights = true;
    else if (a == "--verify") verify = true;
    else if (a == "--dx") o.dx = std::atof(next());
    else if (a == "--m") o.m = std::atoi(next());
    else if (a == "--steps") o.steps = std::atol(next());
    else if (a == "--dt") o.dt = std::atof(next());
    else if (a == "-h" || a == "--help") {
      std::fputs(USAGE, stdout);
      return 0;
    } else throw std::runtime_error("unknown option " + a + " (see --help)");
  }
  if (out.empty()) out = "results/Ex" + std::to_string(o.example) + "-" + o.model + "-" + o.scheme;
  if (auto dir = std::filesystem::path(out).parent_path(); !dir.empty()) std::filesystem::create_directories(dir);

  auto t0 = std::chrono::steady_clock::now();
  Problem P;
  P.build(o);
  const Example& ex = P.ex;
  std::printf("Example %d (%s): %s, %s scheme", ex.id, ex.title.c_str(), o.model.c_str(), o.scheme.c_str());
  if (o.scheme != "standard") std::printf(", Q%d%s", o.degree, o.scheme == "reduced" ? "-R" : "");
  std::printf(", omega = %s, nu = %.4g\n", o.omega.c_str(), o.nu);
  std::printf("grid %d x %d x %d = %ld nodes", P.nx, P.ny - 2 * P.layers, P.nz, P.body_nodes());
  if (P.layers) std::printf(" + %ld in the loading layers", P.n - P.body_nodes());
  std::printf(", dx = %g mm, m = %d, family %d nodes", ex.dx * 1e3, ex.m, P.ns);
  if (o.scheme != "standard") std::printf(", rule %d active (%s)", P.nact, P.rule_file.c_str());
  std::printf("\nc = %.6g, s0 = %.6g, %ld nodes start with the rule\n", P.c, P.s0, P.n_rule_initial);
  std::printf("bond states: %.2f GB\n", P.st.size() / 1e9);

  Ctx C = P.ctx();
  auto make_engine = [&](const Ctx& c) -> std::unique_ptr<Engine> {
    if (gpu) {
#ifdef PD_WITH_CUDA
      return make_cuda_engine(c, gpu_id);
#else
      throw std::runtime_error("this build has no GPU support; configure with -DPD_CUDA=ON");
#endif
    }
    return make_omp_engine(c);
  };
  if (verify) {
    // Quadratic displacement u_x = eps (x^2 + y^2), u_y = u_z = 0 about the center of the box,
    // no breaking, one step with dt = 0: the force density equals the Navier operator
    // f_x = 2 eps (lambda + mu) + 4 eps mu, f_y = f_z = 0, if the integrals are exact.
    const double eps = 1e-5, xc = 0.5 * (ex.x0 + ex.x1), yc = 0.5 * (ex.y0 + ex.y1);
    for (long i = 0; i < P.n; ++i) P.ux[i] = real(eps * ((P.x(i) - xc) * (P.x(i) - xc) + (P.y(i) - yc) * (P.y(i) - yc)));
    C.dt = 0, C.s0 = real(1e30), C.load_kind = 0;
    // Checked nodes: complete horizon, and (LPS, whose force also uses the dilatation of the
    // neighbors) neighbors with complete horizons, so that no surface effect enters.
    std::vector<uint8_t> complete(P.n), checked(P.n);
    for (long i = 0; i < P.n; ++i) {
      complete[i] = 1;
      for (int s = 0; s < P.ns; ++s) complete[i] &= P.st[(size_t)i * P.ns + s] == BOND_INTACT;
    }
    for (long i = 0; i < P.n; ++i) {
      checked[i] = complete[i];
      if (o.model == "LPS" && checked[i])
        for (int s = 0; s < P.ns; ++s) checked[i] &= complete[i + P.s_lin[s]];
    }
    auto eng = make_engine(C);
    eng->advance(0, 1);
    eng->to_host();
    const double lambda = o.E * o.nu / ((1 + o.nu) * (1 - 2 * o.nu)), mu = o.E / (2 * (1 + o.nu));
    const double fx = 2 * eps * (lambda + mu) + 4 * eps * mu;
    double err[2] = {0, 0}, mean[2] = {0, 0}, side = 0;
    long cnt[2] = {0, 0};
    for (long i = 0; i < P.n; ++i) {
      if (!checked[i]) continue;
      int k = P.mode[i] == MODE_RULE;
      double e = std::fabs(P.ax[i] * o.rho - fx) / fx;
      err[k] = std::max(err[k], e), mean[k] += e, ++cnt[k];
      side = std::max(side, std::max(std::fabs(P.ay[i] * o.rho), std::fabs(P.az[i] * o.rho)) / fx);
    }
    std::printf("verify: u_x = eps (x^2 + y^2); exact f_x = %.6g N/m^3\n", fx);
    const char* names[2] = {"standard scheme", "rule"};
    for (int k = 0; k < 2; ++k)
      if (cnt[k])
        std::printf("  %-16s %8ld nodes away from surfaces: relative error of f_x max %.3e, mean %.3e\n", names[k], cnt[k],
                    err[k], mean[k] / cnt[k]);
    std::printf("  max |f_y|, |f_z| / f_x: %.3e\n", side);
    return 0;
  }
  std::unique_ptr<Engine> engine = make_engine(C);
  double t_setup = seconds_since(t0);
  std::printf("engine: %s; setup %.1f s\n", engine->name().c_str(), t_setup);
  std::fflush(stdout);

  // Time loop, in chunks between outputs. Only the stepping is timed.
  double t_run = 0;
  long step = 0;
  const long steps = ex.steps;
  while (step < steps) {
    long chunk = steps - step;
    if (progress > 0) chunk = std::min(chunk, progress - step % progress);
    if (snapshots > 0) chunk = std::min(chunk, snapshots - step % snapshots);
    auto t1 = std::chrono::steady_clock::now();
    engine->advance(step, chunk);
    t_run += seconds_since(t1);
    step += chunk;
    bool show = progress > 0 && step % progress == 0, snap = snapshots > 0 && step % snapshots == 0;
    if (show || snap) {
      engine->to_host();
      if (show)
        std::printf("step %6ld  t = %.4g us  rule nodes %ld  run time %.1f s\n", step, step * ex.dt * 1e6,
                    P.count_rule(), t_run);
      if (snap) P.write_slice(out + "-slice-" + std::to_string(step) + ".csv", out + ", step " + std::to_string(step));
      std::fflush(stdout);
    }
  }
  engine->to_host();
  std::printf("%ld steps in %.2f s (%.4g s per step); %ld nodes still use the rule\n", steps, t_run,
              steps ? t_run / steps : 0.0, P.count_rule());

  auto t2 = std::chrono::steady_clock::now();
  std::string src = std::filesystem::path(out).filename().string() + "-" + std::to_string(steps);
  P.write_slice(out + "-slice.csv", src);
  if (!slice.empty()) P.write_slice(slice, src);
  if (write3d) P.write_3d(out + ".csv");
  long broken = 0;
  for (auto b : P.st) broken += b == BOND_BROKEN;
  FILE* f = std::fopen((out + ".json").c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + out + ".json");
  std::fprintf(f,
               "{\n  \"example\": %d, \"model\": \"%s\", \"scheme\": \"%s\", \"degree\": %d, \"omega\": \"%s\", "
               "\"nu\": %.6g,\n  \"rule\": \"%s\", \"rule_active\": %d, \"family\": %d,\n"
               "  \"nodes\": [%d, %d, %d], \"loading_layers\": %d, \"dx\": %.6g, \"m\": %d, \"steps\": %ld, \"dt\": %.6g,\n"
               "  \"E\": %.6g, \"rho\": %.6g, \"G0\": %.6g, \"c\": %.8g, \"s0\": %.8g,\n"
               "  \"rule_nodes_initial\": %ld, \"rule_nodes_final\": %ld, \"broken_bonds\": %ld,\n"
               "  \"engine\": \"%s\", \"precision\": \"%s\", \"check_all\": %s, \"pair_weights\": %s,\n"
               "  \"setup_s\": %.3f, \"run_s\": %.3f\n}\n",
               ex.id, o.model.c_str(), o.scheme.c_str(), o.degree, o.omega.c_str(), o.nu, P.rule_file.c_str(),
               P.nact, P.ns, P.nx, P.ny - 2 * P.layers, P.nz, P.layers, ex.dx, ex.m, steps, ex.dt, o.E, o.rho, o.G0, P.c, P.s0,
               P.n_rule_initial, P.count_rule(), broken, engine->name().c_str(),
               sizeof(real) == 8 ? "double" : "single", o.check_all ? "true" : "false", o.pair_weights ? "true" : "false", t_setup, t_run);
  std::fclose(f);
  std::printf("output %s.* written in %.1f s\n", out.c_str(), seconds_since(t2));
  return 0;
} catch (std::exception& e) {
  std::fprintf(stderr, "error: %s\n", e.what());
  return 1;
}
