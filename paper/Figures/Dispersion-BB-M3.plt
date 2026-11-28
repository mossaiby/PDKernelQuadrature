# Dispersion error for BB-PD, m = 3: longitudinal (top) and transverse (bottom) waves,
# total (left) and reduced (right) quadrature.  Run from paper/Figures:
#   gnuplot Dispersion-BB-M3.plt                 (EPS)
#   gnuplot -e "fmt='pdf'" Dispersion-BB-M3.plt  (PDF for pdflatex)
#   add -e "rel=1" for the relative error |e|/omega_exact (column 5: exact omega/c0, c0 = sqrt(E/rho))
# All frequencies in the data are normalized by c0 = sqrt(E/rho), so they are in 1/m.
if (!exists("fmt")) fmt = "eps"
if (!exists("rel")) rel = 0
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.5in,4.4in", fmt)
set output (rel ? "Dispersion-BB-M3-rel." : "Dispersion-BB-M3.") . fmt
set encoding utf8
set minussign
set datafile separator ","

#set grid
#set logscale y
#set format y "10^{/*0.7 %L}"

d = "data/dispersion/"
set xr [0:3200]
set xtics 0,500,3000
set mxtics 1
set xlabel "wavenumber {/:Italic k} [1/m]"
if (rel) { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic ω} (%s)", s) } else { ylab(s) = sprintf("|{/:Italic e}_{/:Italic ω}|/{/:Italic c}_0 (%s) [1/m]", s) }
y(c) = rel ? (column(1) < 10 ? NaN : abs(column(c))/column(5)) : column(c)

set multiplot layout 2,2 margins 0.09,0.98,0.09,0.97 spacing 0.08,0.10
set key left top
set yr [0:*]

set ylabel ylab("longitudinal")
set label 1 "total" at graph 0.5, graph 0.93 center
plot d."BB-Total-M3-L.csv"  using 1:(y(2)) title "standard"            w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
     d."BB-Total-M3-L.csv"  using 1:(y(3)) title "Q0 (degree 0)" w l lt 1 dt (7,5) lw 2 lc "blue",\
     d."BB-Total-M3-L.csv"  using 1:(y(4)) title "Q2 (degree 2)" w l lt 1 dt 1 lw 2 lc "red"
unset key
set label 1 "reduced"
plot d."BB-Reduce-M3-L.csv" using 1:(y(2)) w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
     d."BB-Reduce-M3-L.csv" using 1:(y(3)) w l lt 1 dt (7,5) lw 2 lc "blue",\
     d."BB-Reduce-M3-L.csv" using 1:(y(4)) w l lt 1 dt 1 lw 2 lc "red"
set ylabel ylab("transverse")
set label 1 "total"
plot d."BB-Total-M3-T.csv"  using 1:(y(2)) w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
     d."BB-Total-M3-T.csv"  using 1:(y(3)) w l lt 1 dt (7,5) lw 2 lc "blue",\
     d."BB-Total-M3-T.csv"  using 1:(y(4)) w l lt 1 dt 1 lw 2 lc "red"
set label 1 "reduced"
plot d."BB-Reduce-M3-T.csv" using 1:(y(2)) w l lt 1 dt (10,5,2.5,5) lw 2 lc "black",\
     d."BB-Reduce-M3-T.csv" using 1:(y(3)) w l lt 1 dt (7,5) lw 2 lc "blue",\
     d."BB-Reduce-M3-T.csv" using 1:(y(4)) w l lt 1 dt 1 lw 2 lc "red"
unset multiplot
