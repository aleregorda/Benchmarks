set term pdfcairo size 10,8 enhanced transparent
set grid
dir="./"
set output './plot.pdf'
set key bottom right font 'Helvetic,16'
set datafile separator ","
set xtics auto font 'Helvetic,20'
set ytics auto font 'Helvetic,16'
set logscale x

set multiplot

set size 1,0.33
set origin 0.0,0.66
set ylabel offset 0,-0.5 '{/Helvetic=20 RMS}'
set format x '10^{%T}'
set format y '%g'
plot dir.'results_data.csv' skip 1 using 1:2 w lp lw 6 lc 'black' notitle

set size 1,0.33
set origin 0.0,0.33
set format x '10^{%T}'
set format y '%g'
set ylabel '{/Helvetic=20 Overshoot}'
plot dir.'results_data.csv' skip 1 using 1:4 w lp lw 6 lc 'black' notitle

set size 1,0.33
set origin 0.0,0.0
set format x '10^{%T}'
set format y '%g'
set xlabel '{/Helvetic=20 ndof}'
set ylabel '{/Helvetic=20 Pressure}'
plot dir.'results_data.csv' skip 1 using 1:3 w lp lw 6 lc 'black' notitle

unset multiplot