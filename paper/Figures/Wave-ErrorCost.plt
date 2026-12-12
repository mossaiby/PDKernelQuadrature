# Wave example: relative error of the final displacement against the exact solution, versus the
# number of bond evaluations of the run, for m = 3 to 6 (points from left to right on each curve).
# Rows: BB-PD and LPS (nu = 1/3); columns: pulse width ell = delta, delta/2 and dx = delta/m.
# Solid lines and filled points: Gaussian influence function; dashed lines and open points: constant.
# Data from wave/run_wave.sh and wave/plot_data.py. Run from paper/Figures:
#   gnuplot Wave-ErrorCost.plt               (PDF; add -e "fmt='eps'" for EPS)
if (!exists("fmt")) fmt = "pdf"
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.5in,4.6in", fmt)
set output "Wave-ErrorCost." . fmt
set encoding utf8
set minussign
set datafile separator ","

d = "data/wave/"
f(model, om, sn, s) = sprintf("%s%s-%s-%s-sigma%s.csv", d, model, om, sn, s)

set logscale xy
set xr [3e7:5e10]
set yr [1e-6:3]
set format y "10^{/*0.7 %L}"
set format x "10^{/*0.7 %L}"
set mxtics 10
set mytics 10
set grid xtics ytics lc "gray85" lw 0.5
set label 1 "" at graph 0.04, graph 0.07 left

set multiplot layout 2,3 margins 0.09,0.98,0.1,0.97 spacing 0.06,0.07

do for [model in "BB LPS"] {
  do for [s in "1 0.5 dx"] {
    set label 1 sprintf("%s, {/:Italic ℓ} = %s", model eq "BB" ? "BB-PD" : "LPS, {/:Italic ν} = 1/3", s eq "1" ? "{/:Italic δ}" : (s eq "0.5" ? "{/:Italic δ}/2" : "Δ{/:Italic x}"))
    if (s eq "1") { set ylabel "relative error" } else { unset ylabel }
    if (model eq "LPS") { set xlabel "bond evaluations" } else { unset xlabel }
    if (model eq "LPS" && s eq "1") { set key at graph 0.03, graph 0.14 left bottom samplen 3 spacing 1.1 box opaque width 1 } else { unset key }
    plot f(model, "gauss", "standard", s) using 2:3 title "standard" w lp lt 1 dt 1 lw 1.5 pt 7 ps 0.6 lc "black",\
         f(model, "gauss", "full", s)     using 2:3 title "Q4"       w lp lt 1 dt 1 lw 1.5 pt 7 ps 0.6 lc "red",\
         f(model, "gauss", "reduced", s)  using 2:3 title "Q4-R"     w lp lt 1 dt 1 lw 1.5 pt 7 ps 0.6 lc "blue",\
         NaN title "Gaussian {/:Italic ω}" w lp lt 1 dt 1 lw 1.5 pt 7 ps 0.6 lc "gray40",\
         NaN title "constant {/:Italic ω}" w lp lt 1 dt (6,4) lw 1.5 pt 6 ps 0.6 lc "gray40",\
         f(model, "const", "standard", s) using 2:3 notitle w lp lt 1 dt (6,4) lw 1.5 pt 6 ps 0.6 lc "black",\
         f(model, "const", "full", s)     using 2:3 notitle w lp lt 1 dt (6,4) lw 1.5 pt 6 ps 0.6 lc "red",\
         f(model, "const", "reduced", s)  using 2:3 notitle w lp lt 1 dt (6,4) lw 1.5 pt 6 ps 0.6 lc "blue"
  }
}
unset multiplot
