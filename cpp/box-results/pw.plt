set term pngcairo size 1600,800
set output 'pw.png'
set multiplot layout 2,3
unset key; set palette defined (0 'white', 0.3 'yellow', 0.6 'orange', 1 'red'); set cbr [0:1]; unset colorbox
set datafile separator ','
do for [f in "BB-std BB-pw BB-pwao LPS-std LPS-pw LPS-pwao"] { set title "Ex3 SP ".f; plot 'pw/'.f.'-slice.csv' u 1:2:3 w image }
unset multiplot
