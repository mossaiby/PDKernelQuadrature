// Wave example: a Gaussian pulse in a periodic box, for comparison with the exact solution.
//
// M. Sotudeh, F. Mossaiby, Kernel-adapted quadratures with reduced integration for
// three-dimensional peridynamics (supplementary code).
//
// The box [0, L]^3 is periodic, so every node has a complete horizon and uses the same scheme:
// the standard scheme (paper, eq. Beta) or a quadrature rule of ../quadrature. The initial
// displacement is a Gaussian pulse with a fixed polarization p and zero velocity,
//
//   u0(x) = A p exp(-|x - x_c|^2 / (2 sigma^2)),   x_c = the center of the box,
//
// small enough (strain about 1e-9) for the response to be linear. Its spectrum covers all
// directions of propagation and both polarizations. The force kernels are those of the fracture
// code (kernels.hpp), with no breaking; periodicity comes from ghost layers of thickness m around
// the box, refilled from the periodic images before every force pass. Time integration: velocity
// Verlet, starting from the acceleration of u0.
//
// The exact solution of the continuous model for the same horizon, and the error of the run, are
// computed by ../../wave/wave_error.py from the files written here:
//   PREFIX.bin   final displacement of the N^3 nodes: ux, uy, uz blocks of doubles, x fastest
//   PREFIX.json  parameters, cost (bond evaluations) and run time
//
// Run with --help for the options.
#include <omp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "kernels.hpp"
#include "rules.hpp"

namespace {

const char* USAGE = R"(usage: pdwave [options]

  --model BB|LPS     peridynamic model (default BB)
  --scheme S         standard, full (Q4) or reduced (Q4-R) (default reduced)
  --degree 2|4       rule degree (default 4)
  --omega gauss|const  influence function (default gauss)
  --nu NU            Poisson's ratio, decimal or fraction (default 1/4; BB-PD needs 1/4)
  --m M              horizon ratio delta / dx (default 3)
  --delta D          horizon [m] (default 1e-3)
  --box B            box edge in horizons, L = B delta (default 8)
  --sigma S          width of the pulse in horizons, sigma = S delta (default 0.5)
  --time T           end time in units of delta / c0, c0 = sqrt(E / rho) (default 4)
  --dt-factor F      time step at most F delta / c0, the same for every m (default 0.05)
  --quadrature DIR   folder of the rules (default ../quadrature)
  --out PREFIX       output prefix (default results/wave/<model>-<omega>-<scheme>-M<m>)
  --threads N        OpenMP threads (default: OMP_NUM_THREADS or all cores)
)";

double parse_fraction(const char* s) {
  if (const char* slash = std::strchr(s, '/')) return std::atof(std::string(s, slash).c_str()) / std::atof(slash + 1);
  return std::atof(s);
}

double radial_moment(const std::string& omega, double delta, int p) {
  std::vector<double> x, w;
  gauss_legendre(64, x, w);
  double s = 0;
  for (size_t i = 0; i < x.size(); ++i) {
    double r = 0.5 * delta * (x[i] + 1);
    s += 0.5 * delta * w[i] * influence(omega, r, delta) * std::pow(r, p);
  }
  return s;
}

}  // namespace

int main(int argc, char** argv) try {
  std::string model = "BB", scheme = "reduced", omega = "gauss", quadrature = "../quadrature", out;
  int degree = 4, m = 3;
  double nu = 0.25, delta = 1e-3, box = 8, sigma_d = 0.5, time_d = 4, dt_factor = 0.05;
  const double E = 65e9, rho = 2235.0;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> const char* {
      if (i + 1 >= argc) throw std::runtime_error("missing value after " + a);
      return argv[++i];
    };
    if (a == "--model") model = next();
    else if (a == "--scheme") scheme = next();
    else if (a == "--degree") degree = std::atoi(next());
    else if (a == "--omega") omega = next();
    else if (a == "--nu") nu = parse_fraction(next());
    else if (a == "--m") m = std::atoi(next());
    else if (a == "--delta") delta = std::atof(next());
    else if (a == "--box") box = std::atof(next());
    else if (a == "--sigma") sigma_d = std::atof(next());
    else if (a == "--time") time_d = std::atof(next());
    else if (a == "--dt-factor") dt_factor = std::atof(next());
    else if (a == "--quadrature") quadrature = next();
    else if (a == "--out") out = next();
    else if (a == "--threads") omp_set_num_threads(std::atoi(next()));
    else if (a == "-h" || a == "--help") {
      std::fputs(USAGE, stdout);
      return 0;
    } else throw std::runtime_error("unknown option " + a + " (see --help)");
  }
  if (model != "BB" && model != "LPS") throw std::runtime_error("model must be BB or LPS");
  if (model == "BB" && std::fabs(nu - 0.25) > 1e-12) throw std::runtime_error("BB-PD in 3D has nu = 1/4");
  if (scheme != "standard" && scheme != "full" && scheme != "reduced")
    throw std::runtime_error("scheme must be standard, full or reduced");
  if (out.empty()) out = "results/wave/" + model + "-" + omega + "-" + scheme + "-M" + std::to_string(m);
  if (auto dir = std::filesystem::path(out).parent_path(); !dir.empty()) std::filesystem::create_directories(dir);

  // Grid: N^3 nodes at the cell centers, padded by g = m ghost layers on every side.
  const double dx = delta / m;
  const int N = (int)std::lround(box * m), g = m, P = N + 2 * g;
  const long np = (long)P * P * P, n = (long)N * N * N;
  auto lin = [&](long ix, long iy, long iz) { return ix + P * (iy + P * iz); };

  // Material and time step.
  const double kappa = E / (3 * (1 - 2 * nu)), mu = E / (2 * (1 + nu)), c0 = std::sqrt(E / rho);
  const double c = 9 * kappa / (2 * PI * radial_moment(omega, delta, 3));
  const double T = time_d * delta / c0;
  const long steps = (long)std::ceil(T / (dt_factor * delta / c0) - 1e-9);
  const double dt = T / steps;

  // Rule and stencil, the active offsets first.
  Rule rule;
  std::string rule_file;
  if (scheme != "standard") {
    rule_file = rule_path(quadrature, model, omega, scheme == "reduced", m, nu);
    rule = read_rule(rule_file);
  }
  auto offs = family_offsets(m);
  std::vector<int> order(offs.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int p, int q) {
    bool ap = rule.weight(offs[p], degree) != 0, aq = rule.weight(offs[q], degree) != 0;
    return ap && !aq;
  });
  const int ns = (int)offs.size();
  int nact = 0;
  std::vector<long> s_lin;
  std::vector<int> s_mirror;
  std::vector<real> s_ex, s_ey, s_ez, s_xi, s_om, s_wstd, s_wrule;
  std::map<std::array<int, 3>, int> index;
  for (int k = 0; k < ns; ++k) {
    auto& a = offs[order[k]];
    double r = std::sqrt(double(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]));
    double w = rule.weight(a, degree);
    nact += w != 0;
    s_lin.push_back(lin(a[0], a[1], a[2]));
    s_ex.push_back(a[0] * dx), s_ey.push_back(a[1] * dx), s_ez.push_back(a[2] * dx);
    s_xi.push_back(r * dx);
    s_om.push_back(influence(omega, r * dx, delta));
    s_wstd.push_back(beta_standard(r, m) * dx * dx * dx);
    s_wrule.push_back(w * dx * dx * dx);
    index[a] = k;
  }
  for (int k = 0; k < ns; ++k) {
    auto& a = offs[order[k]];
    s_mirror.push_back(index.at({-a[0], -a[1], -a[2]}));
  }
  const bool use_rule = scheme != "standard";
  if (use_rule && nact == 0) throw std::runtime_error("the rule has no active nodes: " + rule_file);
  const std::vector<real>& W = use_rule ? s_wrule : s_wstd;
  double q = 0;
  for (int k = 0; k < ns; ++k) q += s_om[k] * s_xi[k] * s_xi[k] * W[k];
  const int bonds = use_rule ? nact : ns;  // bonds evaluated per node and pass

  // Interior nodes and ghost nodes with their periodic images.
  std::vector<long> inner, ghost, image;
  inner.reserve(n);
  for (long iz = 0; iz < P; ++iz)
    for (long iy = 0; iy < P; ++iy)
      for (long ix = 0; ix < P; ++ix) {
        long jx = ((ix - g) % N + N) % N, jy = ((iy - g) % N + N) % N, jz = ((iz - g) % N + N) % N;
        bool in = ix >= g && ix < g + N && iy >= g && iy < g + N && iz >= g && iz < g + N;
        if (in) inner.push_back(lin(ix, iy, iz));
        else ghost.push_back(lin(ix, iy, iz)), image.push_back(lin(jx + g, jy + g, jz + g));
      }

  // Node fields. All bonds are intact and never break, so every node shares one row of bond
  // states (st_i = 0).
  std::vector<real> ux(np, 0), uy(np, 0), uz(np, 0), vx(np, 0), vy(np, 0), vz(np, 0), ax(np, 0), ay(np, 0),
      az(np, 0), theta(np, 0), qinv(np, real(1 / q)), qstd(np, real(1 / q));
  std::vector<uint8_t> st(ns, BOND_INTACT), mode(np, use_rule ? MODE_RULE : MODE_STANDARD), broke(np, 0), tag(np, 0);
  std::vector<uint8_t> mode_next = mode;

  // Initial pulse: amplitude A = 1e-9 sigma (strain about 1e-9), polarization p = <2, 3, 6> / 7.
  const double sigma = sigma_d * delta, A = 1e-9 * sigma, L = N * dx, xc = 0.5 * L;
  const double p[3] = {2.0 / 7, 3.0 / 7, 6.0 / 7};
  for (long iz = 0; iz < N; ++iz)
    for (long iy = 0; iy < N; ++iy)
      for (long ix = 0; ix < N; ++ix) {
        double x = (ix + 0.5) * dx - xc, y = (iy + 0.5) * dx - xc, z = (iz + 0.5) * dx - xc;
        double a = A * std::exp(-(x * x + y * y + z * z) / (2 * sigma * sigma));
        long i = lin(ix + g, iy + g, iz + g);
        ux[i] = real(a * p[0]), uy[i] = real(a * p[1]), uz[i] = real(a * p[2]);
      }

  Ctx C;
  C.n = np, C.ns = ns, C.nact = nact;
  C.s_lin = s_lin.data(), C.s_mirror = s_mirror.data();
  C.s_ex = s_ex.data(), C.s_ey = s_ey.data(), C.s_ez = s_ez.data(), C.s_xi = s_xi.data();
  C.s_om = s_om.data(), C.s_wstd = s_wstd.data(), C.s_wrule = s_wrule.data();
  C.st = st.data(), C.st_i = 0, C.st_s = 1;
  C.ux = ux.data(), C.uy = uy.data(), C.uz = uz.data();
  C.vx = vx.data(), C.vy = vy.data(), C.vz = vz.data();
  C.ax = ax.data(), C.ay = ay.data(), C.az = az.data();
  C.theta = theta.data(), C.qinv = qinv.data(), C.qstd_inv = qstd.data(), C.qrule_inv = real(1 / q);
  C.mode = mode.data(), C.mode_next = mode_next.data(), C.broke = broke.data(), C.tag = tag.data();
  C.lps = model == "LPS";
  C.rho = rho, C.c = c, C.kappa = kappa, C.mu = mu, C.s0 = real(1e30);
  C.load_kind = 0, C.load = 0, C.dt = dt;
  C.check_all = 0, C.pair_weights = 0;

  const long ni = (long)inner.size(), ng = (long)ghost.size();
  auto fill = [&](std::vector<real>& f) {
#pragma omp for schedule(static)
    for (long k = 0; k < ng; ++k) f[ghost[k]] = f[image[k]];
  };
  auto forces = [&]() {  // inside a parallel region
    fill(ux), fill(uy), fill(uz);
    if (C.lps) {
#pragma omp for schedule(static)
      for (long k = 0; k < ni; ++k) lps_theta(C, inner[k]);
      fill(theta);
#pragma omp for schedule(static)
      for (long k = 0; k < ni; ++k) lps_force(C, inner[k]);
    } else {
#pragma omp for schedule(static)
      for (long k = 0; k < ni; ++k) bb_force(C, inner[k]);
    }
  };

  std::printf("pdwave: %s, %s scheme, omega = %s, nu = %.4g, m = %d, grid %d^3 (+ %d ghost layers), "
              "family %d, %d bonds per node%s%s\n",
              model.c_str(), scheme.c_str(), omega.c_str(), nu, m, N, g, ns, bonds,
              use_rule ? ", rule " : "", rule_file.c_str());
  std::printf("dt = %.6g s, %ld steps to t = %.6g s, %d threads\n", dt, steps, T, omp_get_max_threads());

  // Initial acceleration of u0, with zero velocity.
#pragma omp parallel
  forces();
  std::fill(vx.begin(), vx.end(), 0), std::fill(vy.begin(), vy.end(), 0), std::fill(vz.begin(), vz.end(), 0);

  auto t0 = std::chrono::steady_clock::now();
#pragma omp parallel
  for (long s = 1; s <= steps; ++s) {
#pragma omp for schedule(static)
    for (long k = 0; k < ni; ++k) kick_drift(C, inner[k], real(s * dt));
    forces();
  }
  const double run_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  // Output.
  {
    std::vector<double> buf(3 * n);
    for (long k = 0; k < ni; ++k) buf[k] = ux[inner[k]], buf[n + k] = uy[inner[k]], buf[2 * n + k] = uz[inner[k]];
    FILE* f = std::fopen((out + ".bin").c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write " + out + ".bin");
    std::fwrite(buf.data(), sizeof(double), buf.size(), f);
    std::fclose(f);
  }
  const double evals = (double)n * bonds * steps * (C.lps ? 2 : 1);
  FILE* f = std::fopen((out + ".json").c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + out + ".json");
  std::fprintf(f,
               "{\n  \"model\": \"%s\", \"scheme\": \"%s\", \"degree\": %d, \"omega\": \"%s\", \"nu\": %.17g,\n"
               "  \"m\": %d, \"N\": %d, \"delta\": %.17g, \"dx\": %.17g, \"box\": %.17g, \"sigma\": %.17g,\n"
               "  \"amplitude\": %.17g, \"polarization\": [%.17g, %.17g, %.17g],\n"
               "  \"E\": %.17g, \"rho\": %.17g, \"kappa\": %.17g, \"mu\": %.17g, \"c\": %.17g,\n"
               "  \"dt\": %.17g, \"steps\": %ld, \"time\": %.17g,\n"
               "  \"family\": %d, \"active\": %d, \"bonds_per_node\": %d, \"bond_evaluations\": %.17g,\n"
               "  \"rule\": \"%s\", \"single\": %s, \"threads\": %d, \"run_s\": %.3f\n}\n",
               model.c_str(), scheme.c_str(), degree, omega.c_str(), nu, m, N, delta, dx, box, sigma, A, p[0], p[1],
               p[2], E, rho, kappa, mu, c, dt, steps, T, ns, nact, bonds, evals, rule_file.c_str(),
               sizeof(real) == 4 ? "true" : "false", omp_get_max_threads(), run_s);
  std::fclose(f);
  std::printf("done in %.2f s, %.3g bond evaluations; wrote %s.bin and %s.json\n", run_s, evals, out.c_str(),
              out.c_str());
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "pdwave: %s\n", e.what());
  return 1;
}
