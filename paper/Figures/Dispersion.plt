# Dispersion error for one horizon ratio m and one influence function: BB-PD (top two rows)
# and LPS (bottom two rows), longitudinal and transverse waves, full (left) and reduced (right)
# rules, standard scheme and Q4 only (the Q2 errors are in the paper's summary table). The LPS panels show nu = 1/3 (data/dispersion/) and, in lighter shades, nu = 1/4
# (data/dispersion/nu-0.25/, from dispersion.py --nu 1/4). Data from dispersion/dispersion.py.
# Run from paper/Figures:
#   gnuplot -e "m=3" Dispersion.plt                          (Gaussian influence function, PDF)
#   gnuplot -e "m=3; om='const'" Dispersion.plt              (constant influence function)
#   add -e "fmt='eps'" for EPS, -e "rel=1" for the relative error |e|/omega_exact
# All frequencies in the data are normalized by c0 = sqrt(E/rho), so they are in 1/m.
if (!exists("m")) m = 3
if (!exists("om")) om = "gauss"
if (!exists("fmt")) fmt = "pdf"
if (!exists("rel")) rel = 0
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.5in,7.9in", fmt)
base = sprintf("Dispersion-%s-M%d", om, m)
set output base . (rel ? "-rel." : ".") . fmt
set encoding utf8
set minussign
set datafile separator ","

d = "data/dispersion/"
# Wavenumbers up to the Nyquist limit pi / dx = m pi / delta, plotted as k delta; the dashed line
# marks k delta = pi, the end of the range over which the free weights of Q4 were fitted.
set xr [0:m*pi]
set xtics ("0" 0, "{/:Italic π}" pi, "2{/:Italic π}" 2*pi, "3{/:Italic π}" 3*pi, "4{/:Italic π}" 4*pi, "5{/:Italic π}" 5*pi, "6{/:Italic π}" 6*pi)
set mxtics 1
set format x ""
set arrow 1 from first pi, graph 0 to first pi, graph 1 nohead dt (4,4) lw 1 lc "gray50" back
if (rel) { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic ω} (%s)", s) } else { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic c}_0 (%s) [1/m]", s) }
# Columns: 1 k, 2-4 L errors (standard, Q2, Q4), 5-7 T errors, 8 exact L, 9 exact T
y(c, ce) = rel ? (column(1) < 10 ? NaN : abs(column(c))/column(ce)) : abs(column(c))
kd(dummy) = column(1) * 1e-3   # k delta, with delta = 1 mm
f(model, sn) = sprintf("%s%s-%s-%s-M%d.csv", d, model, om, sn, m)
# LPS with nu = 1/4 (the fracture examples), drawn in lighter shades of the same line styles
f4(sn) = sprintf("%snu-0.25/LPS-%s-%s-M%d.csv", d, om, sn, m)

set multiplot layout 4,2 margins 0.09,0.98,0.06,0.98 spacing 0.08,0.035
set logscale y
set yr [1e-5:2e3]
set ytics 1e-4,100
set format y "10^{%L}"
set label 1 "" at graph 0.5, graph 0.92 center

do for [model in "BB LPS"] {
  do for [wave in "L T"] {
    c0 = (wave eq "L") ? 2 : 5
    ce = (wave eq "L") ? 8 : 9
    set ylabel ylab(sprintf("%s, %s", model eq "BB" ? "BB-PD" : "LPS", wave eq "L" ? "longitudinal" : "transverse"))
    if (model eq "LPS" && wave eq "T") { set format x "%g"; set xlabel "{/:Italic kδ}" }
    do for [sn in "Full Reduced"] {
      set label 1 (sn eq "Full" ? "full" : "reduced")
      if (wave eq "L" && sn eq "Full") { set key left top } else { unset key }
      if (model eq "BB") {
        plot f(model, sn) using (kd(0)):(y(c0, ce))   title "standard"      w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
             f(model, sn) using (kd(0)):(y(c0+2, ce)) title "Q4 (degree 4)" w l lt 1 dt 1 lw 2 lc "red"
      } else {
        # The two key entries name the shades; the curves themselves have no title.
        plot NaN title "{/:Italic ν} = 1/3" w l lt 1 dt 1 lw 2 lc "gray30",\
             NaN title "{/:Italic ν} = 1/4" w l lt 1 dt 1 lw 2 lc "gray75",\
             f4(sn) using (kd(0)):(y(c0, ce))   notitle w l lt 1 dt (10,5,2.5,5) lw 2 lc "gray65",\
             f4(sn) using (kd(0)):(y(c0+2, ce)) notitle w l lt 1 dt 1 lw 2 lc "#ff9999",\
             f(model, sn) using (kd(0)):(y(c0, ce))   notitle w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
             f(model, sn) using (kd(0)):(y(c0+2, ce)) notitle w l lt 1 dt 1 lw 2 lc "red"
      }
    }
  }
}
unset multiplot
