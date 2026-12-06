set term pngcairo size 1600,450
set output 'sym.png'
set multiplot layout 1,4
unset key; set palette defined (0 'white', 0.3 'yellow', 0.6 'orange', 1 'red'); set cbr [0:1]; unset colorbox
set datafile separator ','
do for [f in "BB-std BB-pw LPS-std LPS-pw"] { set title "Ex3 SP, symmetric shift: ".f; plot 'pw/sym-'.f.'-slice.csv' u 1:2:3 w image }
unset multiplot
