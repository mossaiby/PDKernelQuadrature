// Example 1: dispersion errors of the standard scheme and the Q2/Q4 rules for BB-PD and LPS.
//
// C++/OpenMP port of ../dispersion/dispersion.py; same formulas, same output files.
//
// A plane wave travels along x through an unbounded body. For a rule with points x_i and weights
// w_i (paper, eqs. DispersionBB, DilatationAmplitude, DispersionLPS):
//
//   BB-PD:  rho omega_J^2 = c  sum_i w_i omega(r_i) x_J,i^2 / r_i^3 (1 - cos k x_i)
//   LPS:    rho omega_J^2 = 30 mu / q  sum_i w_i omega(r_i) x_J,i^2 / r_i^2 (1 - cos k x_i)
//                           + (kappa - 5 mu / 3) Theta_k^2            (L wave only)
//           Theta_k = 3 / q  sum_i w_i omega(r_i) x_i sin k x_i,   q = sum_i w_i omega(r_i) r_i^2
//
// with J = L (x_J = x) or T (x_J = y). Every integral, q included, uses the rule. The exact
// frequency uses Gauss-Legendre quadrature in spherical coordinates (400 x 400 points). The BB-PD
// micromodulus is c = 3 E / (pi int_0^delta omega r^3 dr).
//
// Output in <out>/<model>-<omega>-<Full|Reduced>-M<m>.csv with columns
//   k, eL_std, eL_Q2, eL_Q4, eT_std, eT_Q2, eT_Q4, wL_exact, wT_exact
// (e = omega_exact - omega_h; all divided by c0 = sqrt(E / rho), in 1/m), and <out>/summary.csv
// with the mean |e| over 0 < k <= pi / delta.
//
// Usage: pddispersion [--quadrature DIR] [--out DIR] [--nu NU]
//   --quadrature  folder of the rules (default ../quadrature)
//   --out         output folder (default ../paper/Figures/data/dispersion)
//   --nu          Poisson's ratio of the LPS material, a decimal or a fraction such as 1/4
//                 (default 1/3). For another value only LPS is evaluated, with the rules of
//                 <quadrature>/nu-<NU>/, and the results go to <out>/nu-<NU>/.
#include <omp.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "common.hpp"
#include "rules.hpp"

namespace {

constexpr double DELTA = 1.0e-3;  // horizon [m]
constexpr int NK = 3142;          // wavenumbers 0 ... pi / delta
const int M_VALUES[] = {3, 4, 5, 6};

// Point set of a rule: coordinates [m], weights [m^3], influence function, lengths.
struct Points {
  std::vector<double> x, y, w, om, r;
  void add(double px, double py, double pr, double pw, double pom) {
    x.push_back(px), y.push_back(py), r.push_back(pr), w.push_back(pw), om.push_back(pom);
  }
};

// The integrals of the dispersion relations at every k.
struct Integrals {
  std::vector<double> bbL, bbT, lpsL, lpsT, th;
  double q = 0.0;
};

Integrals integrate(const Points& P, const std::vector<double>& k) {
  size_t np = P.w.size(), nk = k.size();
  std::vector<double> cbbL(np), cbbT(np), clpsL(np), clpsT(np), cth(np);
  Integrals I;
  for (size_t i = 0; i < np; ++i) {
    double r = P.r[i], wo = P.w[i] * P.om[i];
    double wbb = wo / (r * r * r), wlps = wo / (r * r);
    cbbL[i] = wbb * P.x[i] * P.x[i];
    cbbT[i] = wbb * P.y[i] * P.y[i];
    clpsL[i] = wlps * P.x[i] * P.x[i];
    clpsT[i] = wlps * P.y[i] * P.y[i];
    cth[i] = wo * P.x[i];
    I.q += wo * r * r;
  }
  for (auto* v : {&I.bbL, &I.bbT, &I.lpsL, &I.lpsT, &I.th}) v->assign(nk, 0.0);
#pragma omp parallel for schedule(dynamic, 4)
  for (long ik = 0; ik < (long)nk; ++ik) {
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    for (size_t i = 0; i < np; ++i) {
      double a = k[ik] * P.x[i], c = 1.0 - std::cos(a), s = std::sin(a);
      s0 += c * cbbL[i];
      s1 += c * cbbT[i];
      s2 += c * clpsL[i];
      s3 += c * clpsT[i];
      s4 += s * cth[i];
    }
    I.bbL[ik] = s0, I.bbT[ik] = s1, I.lpsL[ik] = s2, I.lpsT[ik] = s3;
    I.th[ik] = 3.0 / I.q * s4;
  }
  return I;
}

// Gauss-Legendre in r and t = cos(theta), analytic in the azimuth.
Points exact_points(const std::string& omega, int n = 400) {
  std::vector<double> tr, wr, tt, wt;
  gauss_legendre(n, tr, wr);
  gauss_legendre(n, tt, wt);
  Points P;
  for (int i = 0; i < n; ++i) {
    double R = 0.5 * DELTA * (tr[i] + 1.0), WR = 0.5 * DELTA * wr[i];
    for (int j = 0; j < n; ++j) {
      double T = tt[j];
      // Point on the meridian phi = 0; y^2 is replaced by its azimuthal mean r^2 (1 - t^2) / 2.
      P.add(R * T, R * std::sqrt((1.0 - T * T) / 2.0), R, WR * wt[j] * R * R * 2.0 * PI,
            influence(omega, R, DELTA));
    }
  }
  return P;
}

// Standard scheme: all nodes with 0 < r < delta + dx/2 and the partial-volume factors.
Points standard_points(const std::string& omega, int m) {
  double dx = DELTA / m;
  Points P;
  for (auto& o : family_offsets(m)) {
    double rr = std::sqrt(double(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]));
    P.add(o[0] * dx, o[1] * dx, rr * dx, beta_standard(rr, m) * dx * dx * dx, influence(omega, rr * dx, DELTA));
  }
  return P;
}

// Nodes and weights of a rule file, for degree 2 or 4.
Points rule_points(const Rule& rule, const std::string& omega, int m, int degree) {
  double dx = DELTA / m;
  Points P;
  for (auto& kv : rule.w) {
    auto& o = kv.first;
    double rr = std::sqrt(double(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]));
    P.add(o[0] * dx, o[1] * dx, rr * dx, kv.second[degree == 2 ? 0 : 1] * dx * dx * dx,
          influence(omega, rr * dx, DELTA));
  }
  return P;
}

// omega / c0 [1/m] of the L and T waves.
void frequencies(const Integrals& I, const std::string& model, double j3, double nu, std::vector<double>& wl,
                 std::vector<double>& wt) {
  size_t nk = I.bbL.size();
  wl.resize(nk), wt.resize(nk);
  for (size_t i = 0; i < nk; ++i) {
    double l, t;
    if (model == "BB") {
      double c_over_e = 3.0 / (PI * j3);
      l = c_over_e * I.bbL[i], t = c_over_e * I.bbT[i];
    } else {
      double mu = 1.0 / (2.0 * (1.0 + nu)), kappa = 1.0 / (3.0 * (1.0 - 2.0 * nu));  // divided by E
      l = 30.0 * mu / I.q * I.lpsL[i] + (kappa - 5.0 * mu / 3.0) * I.th[i] * I.th[i];
      t = 30.0 * mu / I.q * I.lpsT[i];
    }
    wl[i] = std::sqrt(std::max(l, 0.0)), wt[i] = std::sqrt(std::max(t, 0.0));
  }
}

double parse_nu(const char* s) {
  double nu;
  if (const char* slash = std::strchr(s, '/'))
    nu = std::atof(std::string(s, slash).c_str()) / std::atof(slash + 1);
  else
    nu = std::atof(s);
  if (!(nu > -1.0 && nu < 0.5)) throw std::runtime_error("Poisson's ratio outside (-1, 1/2)");
  return nu;
}

}  // namespace

int main(int argc, char** argv) try {
  std::string qdir = "../quadrature", out = "../paper/Figures/data/dispersion";
  double nu = 1.0 / 3.0;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> const char* {
      if (i + 1 >= argc) throw std::runtime_error("missing value after " + a);
      return argv[++i];
    };
    if (a == "--quadrature") qdir = next();
    else if (a == "--out") out = next();
    else if (a == "--nu") nu = parse_nu(next());
    else if (a == "-h" || a == "--help") {
      std::puts("usage: pddispersion [--quadrature DIR] [--out DIR] [--nu NU]");
      return 0;
    } else throw std::runtime_error("unknown option " + a);
  }
  bool default_nu = std::fabs(nu - 1.0 / 3.0) < 1e-12;
  if (!default_nu) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "/nu-%.6g", nu);
    out += buf;
  }
  std::filesystem::create_directories(out);
  std::vector<std::string> models = default_nu ? std::vector<std::string>{"BB", "LPS"} : std::vector<std::string>{"LPS"};
  std::vector<double> k(NK);
  for (int i = 0; i < NK; ++i) k[i] = PI / DELTA * i / (NK - 1);

  auto t0 = std::chrono::steady_clock::now();
  std::printf("pddispersion: %d threads, nu = %.6g\n", omp_get_max_threads(), nu);
  FILE* sum = std::fopen((out + "/summary.csv").c_str(), "w");
  if (!sum) throw std::runtime_error("cannot write " + out + "/summary.csv");
  std::fprintf(sum, "model,omega,set,m,wave,std,Q2,Q4\n");
  for (std::string omega : {"const", "gauss"}) {
    std::vector<double> gr, gw;
    gauss_legendre(400, gr, gw);
    double j3 = 0.0;
    for (int i = 0; i < 400; ++i) {
      double r = 0.5 * DELTA * (gr[i] + 1.0);
      j3 += 0.5 * DELTA * gw[i] * influence(omega, r, DELTA) * r * r * r;
    }
    Integrals Iex = integrate(exact_points(omega), k);
    for (auto& model : models) {
      std::vector<double> exL, exT;
      frequencies(Iex, model, j3, nu, exL, exT);
      for (int m : M_VALUES) {
        std::vector<double> sL, sT;
        frequencies(integrate(standard_points(omega, m), k), model, j3, nu, sL, sT);
        for (bool reduced : {false, true}) {
          Rule rule = read_rule(rule_path(qdir, model, omega, reduced, m, nu));
          std::vector<double> wl[2], wt[2];
          for (int d = 0; d < 2; ++d)
            frequencies(integrate(rule_points(rule, omega, m, d == 0 ? 2 : 4), k), model, j3, nu, wl[d], wt[d]);
          std::string tag = model + "-" + omega + "-" + (reduced ? "Reduced" : "Full") + "-M" + std::to_string(m);
          FILE* f = std::fopen((out + "/" + tag + ".csv").c_str(), "w");
          if (!f) throw std::runtime_error("cannot write " + tag);
          std::fprintf(f, "k,eL_std,eL_Q2,eL_Q4,eT_std,eT_Q2,eT_Q4,wL_exact,wT_exact\n");
          double mean[2][3] = {};
          for (int i = 0; i < NK; ++i) {
            double e[2][3] = {{exL[i] - sL[i], exL[i] - wl[0][i], exL[i] - wl[1][i]},
                              {exT[i] - sT[i], exT[i] - wt[0][i], exT[i] - wt[1][i]}};
            std::fprintf(f, "%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n", k[i], e[0][0], e[0][1],
                         e[0][2], e[1][0], e[1][1], e[1][2], exL[i], exT[i]);
            if (i > 0)
              for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 3; ++b) mean[a][b] += std::fabs(e[a][b]) / (NK - 1);
          }
          std::fclose(f);
          for (int a = 0; a < 2; ++a) {
            std::fprintf(sum, "%s,%s,%s,%d,%c,%.6g,%.6g,%.6g\n", model.c_str(), omega.c_str(),
                         reduced ? "reduced" : "full", m, "LT"[a], mean[a][0], mean[a][1], mean[a][2]);
            std::printf("%-3s %-5s %-7s %d %c %10.4g %10.4g %10.4g\n", model.c_str(), omega.c_str(),
                        reduced ? "reduced" : "full", m, "LT"[a], mean[a][0], mean[a][1], mean[a][2]);
          }
        }
      }
    }
  }
  std::fclose(sum);
  std::printf("done in %.1f s; output in %s\n",
              std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), out.c_str());
  return 0;
} catch (std::exception& e) {
  std::fprintf(stderr, "error: %s\n", e.what());
  return 1;
}
