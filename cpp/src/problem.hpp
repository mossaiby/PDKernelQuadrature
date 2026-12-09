// Fracture examples 2-4 of the paper: geometry, material, grid, families and initial state.
#pragma once

#include <cstdio>
#include <string>
#include <vector>

#include "kernels.hpp"

// Pre-crack through the whole thickness: a segment in the xy plane [m].
struct Crack {
  double x1, y1, x2, y2;
};

struct Example {
  int id = 0;
  std::string title;
  double x0, x1, y0, y1, z0, z1;  // box [m], divided into cubic cells of edge dx
  double dx;                      // grid spacing [m]
  int m;                          // horizon ratio delta / dx
  int steps;
  double dt;                      // time step [s]
  std::vector<Crack> cracks;
  int load_kind;                  // 1: traction on the y faces (body force on the outer cell
                                  //    layers), 2: velocity of fictitious layers of thickness
                                  //    delta outside the y faces
  double load;                    // traction [Pa] or velocity [m/s]
};

Example make_example(int id);

struct Options {
  int example = 2;
  std::string model = "BB";       // BB or LPS
  std::string scheme = "reduced"; // standard, full or reduced
  std::string omega = "gauss";    // const or gauss
  int degree = 4;                 // 2 or 4
  double nu = 0.25;               // Poisson's ratio (BB-PD: must be 1/4)
  double E = 65e9, rho = 2235.0, G0 = 204.0;
  std::string quadrature = "../quadrature";
  std::string rule_file;          // overrides the rule chosen from the quadrature folder
  // Overrides of the example, for tests at a coarser scale.
  double dx = 0;
  int m = 0, steps = -1;
  double dt = 0;
  bool check_all = true;          // rule nodes test all their bonds for breaking
  bool pair_weights = false;      // each end's force state is weighted with its own node's weight
};

// Host copy of the whole problem; ctx() points into it.
struct Problem {
  Options opt;
  Example ex;
  int nx = 0, ny = 0, nz = 0;
  long n = 0;
  double delta = 0, c = 0, s0 = 0, kappa = 0, mu = 0;
  std::string rule_file;
  int rule_active = 0;

  int ns = 0, nact = 0;
  std::vector<long> s_lin;
  std::vector<int> s_mirror, s_a, s_b, s_c;
  std::vector<real> s_ex, s_ey, s_ez, s_xi, s_om, s_wstd, s_wrule;

  std::vector<uint8_t> st, mode, mode_next, broke, tag;
  std::vector<real> ux, uy, uz, vx, vy, vz, ax, ay, az, theta, qinv, qstd_inv;
  real qrule_inv = 0;

  long n_rule_initial = 0;   // nodes that start with the rule

  void build(const Options& o);
  Ctx ctx();

  // Nodes at the centers of the cells. Velocity loading adds `layers` fictitious node layers
  // (thickness delta) outside the top and bottom faces; they are not part of the body.
  int layers = 0;
  double x(long i) const { return ex.x0 + (i % nx + 0.5) * ex.dx; }
  double y(long i) const { return ex.y0 + ((i / nx) % ny - layers + 0.5) * ex.dx; }
  double z(long i) const { return ex.z0 + (i / ((long)nx * ny) + 0.5) * ex.dx; }
  bool in_body(long i) const { int iy = (i / nx) % ny; return iy >= layers && iy < ny - layers; }
  long body_nodes() const { return (long)nx * (ny - 2 * layers) * nz; }
  double damage(long i) const;
  long count_rule() const;
  void write_3d(const std::string& path) const;
  void write_slice(const std::string& path, const std::string& source) const;

  // Crack history on the mid-thickness node layer. A node counts as cracked once its damage
  // reaches `history_damage` and it had no broken bond at the start (so the pre-cracks do not
  // count). history_start() records the start; history_row() writes one line of PREFIX-history.csv.
  double history_damage = 0.4;
  std::vector<uint8_t> hist_fresh;
  void history_start();
  void history_header(FILE* f) const;
  void history_row(FILE* f, long step, long rule_nodes) const;
};
