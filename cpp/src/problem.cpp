#include "problem.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <stdexcept>

#include "rules.hpp"

Example make_example(int id) {
  Example e;
  e.id = id;
  const double mm = 1e-3;
  if (id == 2) {
    // Crack branching: 100 x 40 x 5 mm, pre-crack of 50 mm from the left edge along y = 0,
    // traction of 12 MPa on the top and bottom faces.
    e.title = "crack branching in a pre-cracked plate";
    e.x0 = 0, e.x1 = 100 * mm, e.y0 = -20 * mm, e.y1 = 20 * mm, e.z0 = 0, e.z1 = 5 * mm;
    e.dx = 0.25 * mm, e.m = 5, e.steps = 5000, e.dt = 10e-9;
    e.cracks = {{-1 * mm, 0, 50 * mm, 0}};  // starts outside the plate, so the edge bonds are cut
    e.load_kind = 1, e.load = 12e6;
  } else if (id == 3) {
    // Three pre-cracks of 5 mm meeting at the center of a 20 x 20 x 4.8 mm plate, one to the
    // left and two to the right at +-45 degrees; the y faces move apart at 0.5 m/s.
    e.title = "plate with three pre-cracks";
    e.x0 = -10 * mm, e.x1 = 10 * mm, e.y0 = -10 * mm, e.y1 = 10 * mm, e.z0 = 0, e.z1 = 4.8 * mm;
    e.dx = 0.1 * mm, e.m = 3, e.steps = 6500, e.dt = 5e-9;
    double c = 5 * mm * std::cos(PI / 4);
    e.cracks = {{0, 0, -5 * mm, 0}, {0, 0, c, c}, {0, 0, c, -c}};
    e.load_kind = 2, e.load = 0.5;
  } else if (id == 4) {
    // Two parallel pre-cracks of 5 mm at 60 degrees, inner tips at (-1, 0) and (1, 0) mm; the
    // y faces move apart at 1 m/s.
    e.title = "plate with two parallel pre-cracks";
    e.x0 = -10 * mm, e.x1 = 10 * mm, e.y0 = -10 * mm, e.y1 = 10 * mm, e.z0 = 0, e.z1 = 4.8 * mm;
    e.dx = 0.1 * mm, e.m = 4, e.steps = 3500, e.dt = 5e-9;
    double cx = 5 * mm * std::cos(PI / 3), cy = 5 * mm * std::sin(PI / 3);
    e.cracks = {{-1 * mm - cx, -cy, -1 * mm, 0}, {1 * mm, 0, 1 * mm + cx, cy}};
    e.load_kind = 2, e.load = 1.0;
  } else {
    throw std::runtime_error("unknown example " + std::to_string(id) + " (2, 3 or 4)");
  }
  return e;
}

namespace {

double orient(double ax, double ay, double bx, double by, double cx, double cy) {
  return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}

// A pre-crack, with the side (+1 or -1 of orient) given to nodes that lie exactly on its line.
struct Cut {
  Crack k;
  int tie;
};

// Does the bond P-Q cross the crack A-B (in the xy plane)? A crack tip that only touches the bond
// does not count; a node on the crack line counts as being on side `tie`.
bool crosses(double px, double py, double qx, double qy, const Cut& c) {
  const Crack& k = c.k;
  auto side = [&](double d) { return d > 0 ? 1 : d < 0 ? -1 : c.tie; };
  int s1 = side(orient(k.x1, k.y1, k.x2, k.y2, px, py)), s2 = side(orient(k.x1, k.y1, k.x2, k.y2, qx, qy));
  double d3 = orient(px, py, qx, qy, k.x1, k.y1), d4 = orient(px, py, qx, qy, k.x2, k.y2);
  return s1 != s2 && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
}

// int_0^delta omega(r) r^p dr by Gauss-Legendre.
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

void Problem::build(const Options& o) {
  opt = o;
  ex = make_example(o.example);
  if (o.dx > 0) ex.dx = o.dx;
  if (o.m > 0) ex.m = o.m;
  if (o.steps >= 0) ex.steps = o.steps;
  if (o.dt > 0) ex.dt = o.dt;
  if (o.model != "BB" && o.model != "LPS") throw std::runtime_error("model must be BB or LPS");
  if (o.model == "BB" && std::fabs(o.nu - 0.25) > 1e-12)
    throw std::runtime_error("BB-PD in 3D has nu = 1/4");
  if (o.scheme != "standard" && o.scheme != "full" && o.scheme != "reduced")
    throw std::runtime_error("scheme must be standard, full or reduced");
  if (o.degree != 2 && o.degree != 4) throw std::runtime_error("degree must be 2 or 4");

  const double dx = ex.dx;
  const int m = ex.m;
  delta = m * dx;
  layers = ex.load_kind == 2 ? m : 0;
  nx = (int)std::lround((ex.x1 - ex.x0) / dx);
  ny = (int)std::lround((ex.y1 - ex.y0) / dx) + 2 * layers;
  nz = (int)std::lround((ex.z1 - ex.z0) / dx);
  n = (long)nx * ny * nz;

  // Material. The critical stretch follows from G0 with the micromodulus of BB-PD for the same
  // bulk modulus (paper, eqs. Micromodulus and CriticalStretch), for both models.
  kappa = o.E / (3 * (1 - 2 * o.nu));
  mu = o.E / (2 * (1 + o.nu));
  c = 9 * kappa / (2 * PI * radial_moment(o.omega, delta, 3));
  s0 = std::sqrt(2 * o.G0 / (PI * c * radial_moment(o.omega, delta, 4)));

  // Rule.
  Rule rule;
  if (o.scheme != "standard") {
    rule_file = o.rule_file.empty() ? rule_path(o.quadrature, o.model, o.omega, o.scheme == "reduced", m, o.nu)
                                    : o.rule_file;
    rule = read_rule(rule_file);
    rule_active = rule.active(o.degree);
  }

  // Stencil: the family offsets, those with a nonzero rule weight first.
  auto offs = family_offsets(m);
  for (auto& kv : rule.w) {
    auto& a = kv.first;
    if (a[0] * a[0] + a[1] * a[1] + a[2] * a[2] > m * m + m) throw std::runtime_error("rule node outside the family");
  }
  auto lin = [&](const std::array<int, 3>& a) { return a[0] + (long)nx * (a[1] + (long)ny * a[2]); };
  std::vector<int> order(offs.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int p, int q) {
    bool ap = rule.weight(offs[p], o.degree) != 0, aq = rule.weight(offs[q], o.degree) != 0;
    if (ap != aq) return ap;
    return lin(offs[p]) < lin(offs[q]);
  });
  ns = (int)offs.size();
  nact = 0;
  std::map<std::array<int, 3>, int> index;
  for (int k = 0; k < ns; ++k) {
    auto& a = offs[order[k]];
    double r = std::sqrt(double(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]));
    double w = rule.weight(a, o.degree);
    nact += w != 0;
    s_a.push_back(a[0]), s_b.push_back(a[1]), s_c.push_back(a[2]);
    s_lin.push_back(lin(a));
    s_ex.push_back(a[0] * dx), s_ey.push_back(a[1] * dx), s_ez.push_back(a[2] * dx);
    s_xi.push_back(r * dx);
    s_om.push_back(influence(o.omega, r * dx, delta));
    s_wstd.push_back(beta_standard(r, m) * dx * dx * dx);
    s_wrule.push_back(w * dx * dx * dx);
    index[a] = k;
  }
  for (int k = 0; k < ns; ++k) s_mirror.push_back(index.at({-s_a[k], -s_b[k], -s_c[k]}));
  double q = 0;
  for (int k = 0; k < ns; ++k) q += s_om[k] * s_xi[k] * s_xi[k] * s_wrule[k];
  qrule_inv = q > 0 ? real(1 / q) : real(0);

  // Pre-cracks are cut in coordinates relative to the center of the plate, in which the nodes are
  // exactly symmetric: (i - (n - 1) / 2) dx changes only its sign under a mirror or a half turn,
  // and so does every orientation test. The cut then has the symmetry of the example (Example 3:
  // mirror in y = 0; Example 4: half turn), also for bonds that pass exactly through a crack tip.
  // A node exactly on a crack line is put on one side of it, as if the crack moved slightly along x
  // (along y for a horizontal crack), away from the center (positive if its midpoint is on the
  // center line). Mirrored cracks then give mirrored sides, and the cracks keep their geometry.
  const double xc = 0.5 * (ex.x0 + ex.x1), yc = 0.5 * (ex.y0 + ex.y1);
  std::vector<Cut> cracks;
  for (auto k : ex.cracks) {
    k.x1 -= xc, k.x2 -= xc, k.y1 -= yc, k.y2 -= yc;
    double tx = k.x2 - k.x1, ty = k.y2 - k.y1, L = std::hypot(tx, ty);
    const bool horizontal = std::abs(ty) < 1e-12 * L;
    double off = horizontal ? 0.5 * (k.y1 + k.y2) : 0.5 * (k.x1 + k.x2);
    int move = std::abs(off) < 1e-9 * L || off > 0 ? 1 : -1;
    // orient(A, B, P) of a node P on the line, after the crack moves by `move` along x (or y).
    int tie = horizontal ? (tx > 0 ? -move : move) : (ty > 0 ? move : -move);
    cracks.push_back({k, tie});
  }
  const double cx = 0.5 * (nx - 1), cy = 0.5 * (ny - 1);

  // Bond states, node modes, boundary layers.
  st.assign((size_t)n * ns, BOND_INTACT);
  mode.assign(n, MODE_STANDARD);
  tag.assign(n, 0);
  qstd_inv.assign(n, 0);
  long nrule = 0;
#pragma omp parallel for schedule(dynamic, 1024) reduction(+ : nrule)
  for (long i = 0; i < n; ++i) {
    int ix = i % nx, iy = (i / nx) % ny, iz = i / ((long)nx * ny);
    double px = (ix - cx) * dx, py = (iy - cy) * dx;
    std::vector<const Cut*> near;
    for (auto& c : cracks) {
      const Crack& k = c.k;
      if (px >= std::min(k.x1, k.x2) - delta - dx && px <= std::max(k.x1, k.x2) + delta + dx &&
          py >= std::min(k.y1, k.y2) - delta - dx && py <= std::max(k.y1, k.y2) + delta + dx)
        near.push_back(&c);
    }
    bool complete = true;
    double qs = 0;
    for (int s = 0; s < ns; ++s) {
      uint8_t& b = st[(size_t)i * ns + s];
      int jx = ix + s_a[s], jy = iy + s_b[s], jz = iz + s_c[s];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny || jz < 0 || jz >= nz) {
        b = BOND_ABSENT;
        complete = false;
        continue;
      }
      // The bond end from the integer offsets, in double precision in every build: the single-
      // precision copies s_ex, s_ey would move nodes on or near a crack line to the other side.
      for (auto* k : near)
        if (crosses(px, py, px + s_a[s] * dx, py + s_b[s] * dx, *k)) {
          b = BOND_BROKEN;
          complete = false;
          break;
        }
      if (b == BOND_INTACT) qs += s_om[s] * s_xi[s] * s_xi[s] * s_wstd[s];
    }
    qstd_inv[i] = qs > 0 ? real(1 / qs) : real(0);
    if (complete && o.scheme != "standard") mode[i] = MODE_RULE, ++nrule;
    // Loaded nodes: the outermost cell layers (traction) or the fictitious layers (velocity).
    int nl = std::max(layers, 1);
    if (iy >= ny - nl) tag[i] = 1;
    if (iy < nl) tag[i] = 2;
  }
  n_rule_initial = nrule;
  mode_next = mode;
  broke.assign(n, 0);
  for (auto* v : {&ux, &uy, &uz, &vx, &vy, &vz, &ax, &ay, &az, &theta, &qinv}) v->assign(n, 0);
}

Ctx Problem::ctx() {
  Ctx C;
  C.n = n;
  C.ns = ns, C.nact = nact;
  C.s_lin = s_lin.data(), C.s_mirror = s_mirror.data();
  C.s_ex = s_ex.data(), C.s_ey = s_ey.data(), C.s_ez = s_ez.data(), C.s_xi = s_xi.data();
  C.s_om = s_om.data(), C.s_wstd = s_wstd.data(), C.s_wrule = s_wrule.data();
  C.st = st.data(), C.st_i = ns, C.st_s = 1;
  C.ux = ux.data(), C.uy = uy.data(), C.uz = uz.data();
  C.vx = vx.data(), C.vy = vy.data(), C.vz = vz.data();
  C.ax = ax.data(), C.ay = ay.data(), C.az = az.data();
  C.theta = theta.data(), C.qinv = qinv.data(), C.qstd_inv = qstd_inv.data(), C.qrule_inv = qrule_inv;
  C.mode = mode.data(), C.mode_next = mode_next.data(), C.broke = broke.data(), C.tag = tag.data();
  C.lps = opt.model == "LPS";
  C.rho = opt.rho, C.c = c, C.kappa = kappa, C.mu = mu, C.s0 = s0;
  C.load_kind = ex.load_kind;
  C.load = ex.load_kind == 1 ? real(ex.load / ex.dx) : real(ex.load);  // traction -> body force density
  C.dt = ex.dt;
  C.check_all = opt.check_all;
  C.pair_weights = opt.pair_weights;
  return C;
}

// Damage (paper, eq. Damage): lost share of the family volume, with the standard weights.
double Problem::damage(long i) const {
  double all = 0, intact = 0;
  for (int s = 0; s < ns; ++s) {
    uint8_t b = st[(size_t)i * ns + s];
    if (b == BOND_ABSENT) continue;
    all += s_wstd[s];
    if (b == BOND_INTACT) intact += s_wstd[s];
  }
  return all > 0 ? 1 - intact / all : 0;
}

long Problem::count_rule() const { return std::count(mode.begin(), mode.end(), MODE_RULE); }

// Nodes of the body: X, Y, Z [m], damage, scheme (1: rule, 0: standard); the format of the earlier runs.
void Problem::write_3d(const std::string& path) const {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + path);
  std::fprintf(f, "X,Y,Z,Phi,Type\n");
  for (long i = 0; i < n; ++i)
    if (in_body(i)) std::fprintf(f, "%.10g,%.10g,%.10g,%.6g,%d\n", x(i), y(i), z(i), damage(i), (int)mode[i]);
  std::fclose(f);
}

// Crack history on the node layer iz = nz / 2 (the mid-thickness plane, or the upper of its two
// neighbors for an even number of layers).
void Problem::history_start() {
  const int iz = nz / 2;
  hist_fresh.assign((size_t)nx * ny, 0);
  for (int iy = layers; iy < ny - layers; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      long i = ix + (long)nx * (iy + (long)ny * iz);
      bool fresh = true;
      for (int s = 0; s < ns && fresh; ++s) fresh = st[(size_t)i * ns + s] != BOND_BROKEN;
      hist_fresh[ix + (size_t)nx * iy] = fresh;
    }
}

void Problem::history_header(FILE* f) const {
  std::fprintf(f, "# crack history on the node layer z = %.4f mm: nodes with damage >= %g and no broken bond at the start\n",
               z((long)nx * ny * (nz / 2)) * 1e3, history_damage);
  std::fprintf(f, "# cracked: their number; x, y extent [mm]; branch_x [mm]: smallest x from which at least m\n"
                  "# consecutive columns hold two runs of cracked nodes more than m cells apart (nan: none)\n");
  std::fprintf(f, "step,t_us,rule_nodes,cracked,x_min,x_max,y_min,y_max,branch_x\n");
}

void Problem::history_row(FILE* f, long step, long rule_nodes) const {
  const int iz = nz / 2, m = ex.m;
  long cracked = 0;
  double xmin = NAN, xmax = NAN, ymin = NAN, ymax = NAN, branch = NAN;
  int run_start = -1, streak = 0;
  for (int ix = 0; ix < nx; ++ix) {
    int runs = 0, last = -(1 << 20);
    for (int iy = layers; iy < ny - layers; ++iy) {
      long i = ix + (long)nx * (iy + (long)ny * iz);
      if (!hist_fresh[ix + (size_t)nx * iy] || damage(i) < history_damage) continue;
      ++cracked;
      double px = x(i) * 1e3, py = y(i) * 1e3;
      if (!(px >= xmin)) xmin = px;
      if (!(px <= xmax)) xmax = px;
      if (!(py >= ymin)) ymin = py;
      if (!(py <= ymax)) ymax = py;
      if (iy - last > m) ++runs;
      last = iy;
    }
    if (runs >= 2) {
      if (streak++ == 0) run_start = ix;
      if (streak == m && std::isnan(branch)) branch = x((long)run_start) * 1e3;
    } else streak = 0;
  }
  std::fprintf(f, "%ld,%.6g,%ld,%ld,%.6g,%.6g,%.6g,%.6g,%.6g\n", step, step * ex.dt * 1e6, rule_nodes, cracked, xmin,
               xmax, ymin, ymax, branch);
}

// Mid-thickness plane: x [mm], y [mm], damage; the format of paper/Figures/data/damage.
void Problem::write_slice(const std::string& path, const std::string& source) const {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) throw std::runtime_error("cannot write " + path);
  // With an even number of layers, the mid-plane lies between two of them: their mean.
  int iz1 = nz / 2, iz0 = nz % 2 ? iz1 : iz1 - 1;
  std::fprintf(f, "# x [mm], y [mm], damage; mid-thickness plane z = %.4f mm", 0.5 * (ex.z0 + ex.z1) * 1e3);
  if (iz0 != iz1) std::fprintf(f, " (mean of the node layers at z = %.4f and %.4f mm)", z((long)nx * ny * iz0) * 1e3, z((long)nx * ny * iz1) * 1e3);
  std::fprintf(f, " of %s\n", source.c_str());
  for (int iy = layers; iy < ny - layers; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      long i0 = ix + (long)nx * (iy + (long)ny * iz0), i1 = ix + (long)nx * (iy + (long)ny * iz1);
      std::fprintf(f, "%.6g,%.6g,%.4f\n", x(i0) * 1e3, y(i0) * 1e3, 0.5 * (damage(i0) + damage(i1)));
    }
  std::fclose(f);
}
