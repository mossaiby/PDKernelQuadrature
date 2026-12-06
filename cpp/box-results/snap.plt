set term pngcairo size 1600,800
set output 'snap.png'
set multiplot layout 2,4
unset key; set palette defined (0 'white', 0.01 'yellow', 0.05 'orange', 0.2 'red'); set cbr [0:0.2]; unset colorbox
set datafile separator ','
do for [k in "2000 2250 2500 2750 3000 3250 3500 3750"] { set title "BB Q4-R step ".k; plot 'snap/bb-slice-'.k.'.csv' u 1:2:3 w image }
unset multiplot
