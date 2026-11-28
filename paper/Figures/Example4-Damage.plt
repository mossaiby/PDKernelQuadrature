# Damage at the mid-thickness plane for Example 4 (two parallel pre-cracks).
# Rows: BB-PD (top), OSB-PD (bottom); columns: standard scheme (left), reduced quadrature (right).
# Data: data/damage/Ex4-*.csv (x [mm], y [mm], damage), sliced from the 3D point clouds.
# Run from paper/Figures:  gnuplot Example4-Damage.plt   /   gnuplot -e "fmt='pdf'" Example4-Damage.plt
if (!exists("fmt")) fmt = "eps"
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 5.0in,4.6in", fmt)
set output "Example4-Damage." . fmt
set encoding utf8
set minussign
set datafile separator ","

set palette defined (0 "white", 1 "red")
set cbrange [0:1]
set xr [-10:10]
set yr [-10:10]
set size ratio -1
set tics out scale 0.5
set xtics -10,5,10
set ytics -10,5,10
unset colorbox
d = "data/damage/"

set multiplot layout 2,2 margins 0.08,0.86,0.07,0.95 spacing 0.07,0.09
set title "BB, standard" offset 0,-0.6
plot d."Ex4-BB-standard.csv" using 1:2:3 with image notitle
set title "BB, reduced"
plot d."Ex4-BB-reduced.csv" using 1:2:3 with image notitle
set xlabel "{/:Italic x} [mm]" offset 0,0.5
set title "OSB, standard"
plot d."Ex4-OSB-standard.csv" using 1:2:3 with image notitle
set title "OSB, reduced"
set colorbox user origin 0.89,0.25 size 0.012,0.5
set cbtics 0,0.5,1
set cblabel "damage" offset 1.2,0
plot d."Ex4-OSB-reduced.csv" using 1:2:3 with image notitle
unset multiplot
