# Damage at the mid-thickness plane for Example 3 with Q4-R on the GPU, in double and single precision.
# Rows: BB-PD (top), LPS (bottom); columns: double, single, single minus double.
# Data: data/damage/Ex3-*-reduced.csv (double) and Ex3-*-reduced-single.csv (single); x [mm], y [mm], damage.
# Run from paper/Figures:  gnuplot Example3-Precision.plt   /   gnuplot -e "fmt='pdf'" Example3-Precision.plt
if (!exists("fmt")) fmt = "eps"
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.0in,4.0in", fmt)
set output "Example3-Precision." . fmt
set encoding utf8
set minussign
set datafile separator ","

set xr [-10:10]
set yr [-10:10]
set size ratio -1
set tics out scale 0.5
set xtics -10,5,10
set ytics -10,5,10
unset colorbox
d = "data/damage/"
damage = 'set palette defined (0 "blue", 0.25 "cyan", 0.5 "green", 0.75 "yellow", 1 "red"); set cbrange [0:1]'
diverg = 'set palette defined (-1 "#08306b", -0.5 "#4292c6", 0 "white", 0.5 "#ef3b2c", 1 "#67000d"); set cbrange [-1:1]'

set multiplot layout 2,3 margins 0.08,0.97,0.17,0.95 spacing 0.06,0.10
set ylabel "{/:Italic y} [mm]" offset 1.5,0
set title "BB-PD, double" offset 0,-0.6
@damage
plot d."Ex3-BB-reduced.csv" using 1:2:3 with image notitle
unset ylabel
set title "BB-PD, single"
plot d."Ex3-BB-reduced-single.csv" using 1:2:3 with image notitle
set title "BB-PD, single − double"
@diverg
plot "< paste -d, ".d."Ex3-BB-reduced.csv ".d."Ex3-BB-reduced-single.csv" using 1:2:($6-$3) with image notitle
set xlabel "{/:Italic x} [mm]" offset 0,0.5
set ylabel "{/:Italic y} [mm]" offset 1.5,0
set title "LPS, double"
@damage
plot d."Ex3-OSB-reduced.csv" using 1:2:3 with image notitle
unset ylabel
set title "LPS, single"
set colorbox user horizontal origin 0.22,0.035 size 0.36,0.02
set cbtics 0,0.5,1
set label 1 "damage" at screen 0.21,0.045 right
plot d."Ex3-OSB-reduced-single.csv" using 1:2:3 with image notitle
unset label 1
set title "LPS, single − double"
@diverg
set colorbox user horizontal origin 0.71,0.035 size 0.23,0.02
set cbtics -1,1,1
set label 2 "difference" at screen 0.69,0.045 right
plot "< paste -d, ".d."Ex3-OSB-reduced.csv ".d."Ex3-OSB-reduced-single.csv" using 1:2:($6-$3) with image notitle
unset multiplot
