set term pngcairo size 1600,900
set output 'cmp.png'
set multiplot layout 2,4
unset key; set palette defined (0 'white', 0.3 'yellow', 0.6 'orange', 1 'red'); set cbr [0:1]; unset colorbox
set datafile separator ','
do for [ex in "2 3 4"] { do for [f in "BB-standard BB-reduced LPS-standard LPS-reduced"] { if (ex ne "4") { set title "Ex".ex." ".f; plot 'gpu-dp/Ex'.ex.'-'.f.'-slice.csv' u 1:2:3 w image } } }
unset multiplot
