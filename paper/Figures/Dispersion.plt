# Dispersion error for one horizon ratio m and one influence function: BB-PD (top two rows)
# and LPS (bottom two rows), longitudinal and transverse waves, full (left) and reduced (right)
# rules. Data from dispersion/dispersion.py. Run from paper/Figures:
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
set xr [0:3200]
set xtics 0,500,3000
set mxtics 1
set format x ""
if (rel) { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic ω} (%s)", s) } else { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic c}_0 (%s) [1/m]", s) }
# Columns: 1 k, 2-4 L errors (standard, Q0, Q2), 5-7 T errors, 8 exact L, 9 exact T
y(c, ce) = rel ? (column(1) < 10 ? NaN : abs(column(c))/column(ce)) : abs(column(c))
f(model, sn) = sprintf("%s%s-%s-%s-M%d.csv", d, model, om, sn, m)

set multiplot layout 4,2 margins 0.09,0.98,0.06,0.98 spacing 0.08,0.035
set yr [0:*]
set label 1 "" at graph 0.5, graph 0.92 center

do for [model in "BB LPS"] {
  do for [wave in "L T"] {
    c0 = (wave eq "L") ? 2 : 5
    ce = (wave eq "L") ? 8 : 9
    set ylabel ylab(sprintf("%s, %s", model eq "BB" ? "BB-PD" : "LPS", wave eq "L" ? "longitudinal" : "transverse"))
    if (model eq "LPS" && wave eq "T") { set format x "%g"; set xlabel "wavenumber {/:Italic k} [1/m]" }
    do for [sn in "Full Reduced"] {
      set label 1 (sn eq "Full" ? "full" : "reduced")
      if (model eq "BB" && wave eq "L" && sn eq "Full") { set key left top } else { unset key }
      plot f(model, sn) using 1:(y(c0, ce))   title "standard"      w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
           f(model, sn) using 1:(y(c0+1, ce)) title "Q0 (degree 0)" w l lt 1 dt (7,5) lw 2 lc "blue",\
           f(model, sn) using 1:(y(c0+2, ce)) title "Q2 (degree 2)" w l lt 1 dt 1 lw 2 lc "red"
    }
  }
}
unset multiplot
