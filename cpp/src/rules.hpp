// Families on the uniform grid, the standard scheme and the quadrature rules of ../quadrature.
#pragma once

#include <array>
#include <map>
#include <string>
#include <vector>

// Gauss-Legendre points and weights on [-1, 1].
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w);

// Integer offsets <a, b, c> of the family of the standard scheme, in units of the spacing: every
// node whose cell is at least partly inside the horizon, 0 < r < m + 1/2. The rules use the same nodes.
std::vector<std::array<int, 3>> family_offsets(int m);

// Partial-volume factor of the standard scheme (paper, eq. Beta), r in units of the spacing.
double beta_standard(double r, int m);

// A quadrature rule read from a CSV file of ../quadrature (columns a,b,c,w_Q2,w_Q4). The weights
// are normalized by the cell volume. Offsets missing from the file have zero weight.
struct Rule {
  std::string path;
  std::map<std::array<int, 3>, std::array<double, 2>> w;  // offset -> {w_Q2, w_Q4}
  double weight(const std::array<int, 3>& o, int degree) const;
  int active(int degree) const;                           // number of nonzero weights
};

Rule read_rule(const std::string& path);

// Path of a rule in the quadrature folder: <dir>/[nu-<nu>/]csv/<model>-<omega>-<Full|Reduced>-M<m>.csv.
// BB-PD rules do not depend on nu; LPS rules for nu = 1/3 are in <dir>/csv, others in nu-<nu>/.
std::string rule_path(const std::string& dir, const std::string& model, const std::string& omega,
                      bool reduced, int m, double nu);

// Influence function: "const" (1) or "gauss" (exp(-r^2 / delta^2)).
double influence(const std::string& omega, double r, double delta);
