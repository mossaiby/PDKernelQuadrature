# Damage at the mid-thickness plane for Example 2 with Q4-R on the GPU, in double and single precision.
# Columns: BB-PD (left), LPS (right); rows: double, single, single minus double.
# Data: data/damage/Ex2-*-reduced.csv (double) and Ex2-*-reduced-single.csv (single); x [mm], y [mm], damage.
# Run from paper/Figures:  gnuplot Example2-Precision.plt   /   gnuplot -e "fmt='pdf'" Example2-Precision.plt
# (the difference panels need `paste` on the path, e.g. from Git Bash)
if (!exists("fmt")) fmt = "eps"
eval sprintf("set terminal %scairo enhanced color font 'STIX Two Text,9' size 6.5in,4.4in", fmt)
set output "Example2-Precision." . fmt
set encoding utf8
set minussign
set datafile separator ","

set xr [0:100]
set yr [-20:20]
set size ratio -1
set tics out scale 0.5
set xtics 0,20,100
set ytics -20,20,20
unset colorbox
d = "data/damage/"
damage = 'set palette defined (0 "blue", 0.25 "cyan", 0.5 "green", 0.75 "yellow", 1 "red"); set cbrange [0:1]'
diverg = 'set palette defined (-1 "#08306b", -0.5 "#4292c6", 0 "white", 0.5 "#ef3b2c", 1 "#67000d"); set cbrange [-1:1]'

set multiplot layout 3,2 margins 0.075,0.98,0.15,0.96 spacing 0.07,0.08
@damage
set ylabel "{/:Italic y} [mm]" offset 1.5,0
set title "BB-PD, double" offset 0,-0.6
plot d."Ex2-BB-reduced.csv" using 1:2:3 with image notitle
unset ylabel
set title "LPS, double"
plot d."Ex2-OSB-reduced.csv" using 1:2:3 with image notitle
set ylabel "{/:Italic y} [mm]" offset 1.5,0
set title "BB-PD, single"
plot d."Ex2-BB-reduced-single.csv" using 1:2:3 with image notitle
unset ylabel
set title "LPS, single"
set colorbox user horizontal origin 0.20,0.035 size 0.30,0.02
set cbtics 0,0.5,1
set label 1 "damage" at screen 0.19,0.045 right
plot d."Ex2-OSB-reduced-single.csv" using 1:2:3 with image notitle
unset label 1
unset colorbox
@diverg
set xlabel "{/:Italic x} [mm]" offset 0,0.5
set ylabel "{/:Italic y} [mm]" offset 1.5,0
set title "BB-PD, single − double"
plot "< paste -d, ".d."Ex2-BB-reduced.csv ".d."Ex2-BB-reduced-single.csv" using 1:2:($6-$3) with image notitle
unset ylabel
set title "LPS, single − double"
set colorbox user horizontal origin 0.68,0.035 size 0.25,0.02
set cbtics -1,1,1
set label 2 "difference" at screen 0.66,0.045 right
plot "< paste -d, ".d."Ex2-OSB-reduced.csv ".d."Ex2-OSB-reduced-single.csv" using 1:2:($6-$3) with image notitle
unset multiplot
