# Damage at the mid-thickness plane for Example 2 (crack branching).
# Rows: BB-PD (top), OSB-PD (bottom); columns: standard scheme (left), reduced quadrature (right).
# Data: data/damage/Ex2-*.csv (x [mm], y [mm], damage), sliced from the 3D point clouds.
# Run from paper/Figures:  gnuplot Example2-Damage.plt   /   gnuplot -e "fmt='pdf'" Example2-Damage.plt
if (!exists("fmt")) fmt = "eps"
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.5in,3.2in", fmt)
set output "Example2-Damage." . fmt
set encoding utf8
set minussign
set datafile separator ","

set palette defined (0 "white", 1 "red")
set cbrange [0:1]
set xr [0:100]
set yr [-20:20]
set size ratio -1
set tics out scale 0.5
set xtics 0,20,100
set ytics -20,20,20
unset colorbox
d = "data/damage/"

set multiplot layout 2,2 margins 0.06,0.92,0.07,0.95 spacing 0.07,0.09
set title "BB, standard" offset 0,-0.6
plot d."Ex2-BB-standard.csv" using 1:2:3 with image notitle
set title "BB, reduced"
plot d."Ex2-BB-reduced.csv" using 1:2:3 with image notitle
set xlabel "{/:Italic x} [mm]" offset 0,0.5
set title "OSB, standard"
plot d."Ex2-OSB-standard.csv" using 1:2:3 with image notitle
set title "OSB, reduced"
set colorbox user origin 0.94,0.25 size 0.012,0.5
set cbtics 0,0.5,1
set cblabel "damage" offset 1.2,0
plot d."Ex2-OSB-reduced.csv" using 1:2:3 with image notitle
unset multiplot
