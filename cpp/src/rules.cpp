#include "rules.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  for (int i = 0; i < (n + 1) / 2; ++i) {
    double z = std::cos(3.14159265358979323846 * (i + 0.75) / (n + 0.5)), dp = 0.0;
    for (int it = 0; it < 100; ++it) {
      double p0 = 1.0, p1 = z;
      for (int k = 2; k <= n; ++k) {
        double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = p2;
      }
      dp = n * (z * p1 - p0) / (z * z - 1.0);
      double dz = p1 / dp;
      z -= dz;
      if (std::fabs(dz) < 1e-16) break;
    }
    x[i] = -z;
    x[n - 1 - i] = z;
    w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

std::vector<std::array<int, 3>> family_offsets(int m) {
  std::vector<std::array<int, 3>> out;
  for (int c = -m; c <= m; ++c)
    for (int b = -m; b <= m; ++b)
      for (int a = -m; a <= m; ++a) {
        int r2 = a * a + b * b + c * c;
        if (r2 > 0 && r2 <= m * m + m) out.push_back({a, b, c});  // r < m + 1/2 (r^2 is an integer)
      }
  return out;
}

double beta_standard(double r, int m) {
  if (r <= m - 0.5) return 1.0;
  if (r < m + 0.5) return m + 0.5 - r;
  return 0.0;
}

double Rule::weight(const std::array<int, 3>& o, int degree) const {
  auto it = w.find(o);
  return it == w.end() ? 0.0 : it->second[degree == 2 ? 0 : 1];
}

int Rule::active(int degree) const {
  int n = 0;
  for (auto& kv : w) n += kv.second[degree == 2 ? 0 : 1] != 0.0;
  return n;
}

Rule read_rule(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open rule file " + path);
  Rule r;
  r.path = path;
  std::string line;
  std::getline(f, line);
  if (line.rfind("a,b,c,w_Q2,w_Q4", 0) != 0) throw std::runtime_error("unexpected header in " + path);
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '\r') continue;
    std::array<int, 3> o;
    std::array<double, 2> w;
    if (std::sscanf(line.c_str(), "%d,%d,%d,%lf,%lf", &o[0], &o[1], &o[2], &w[0], &w[1]) != 5)
      throw std::runtime_error("bad line in " + path + ": " + line);
    r.w[o] = w;
  }
  return r;
}

std::string rule_path(const std::string& dir, const std::string& model, const std::string& omega,
                      bool reduced, int m, double nu) {
  std::string sub;
  if (model == "LPS" && std::fabs(nu - 1.0 / 3.0) > 1e-12) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "nu-%.6g/", nu);  // same folder name as the Python code
    sub = buf;
  }
  return dir + "/" + sub + "csv/" + model + "-" + omega + "-" + (reduced ? "Reduced" : "Full") +
         "-M" + std::to_string(m) + ".csv";
}

double influence(const std::string& omega, double r, double delta) {
  if (omega == "const") return 1.0;
  if (omega == "gauss") return std::exp(-(r / delta) * (r / delta));
  throw std::runtime_error("unknown influence function " + omega);
}
