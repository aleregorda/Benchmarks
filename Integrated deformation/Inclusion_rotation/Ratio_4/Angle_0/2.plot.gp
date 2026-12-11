set term pdfcairo size 10,6 enhanced transparent
set grid
dir="./"
set output './tumbling.pdf'
set datafile separator ","
set xtics auto font 'Helvetic,20'
set ytics auto font 'Helvetic,16'
set logscale x

set multiplot

set key bottom right font 'Helvetic,16'
set size 1,0.5
set origin 0.0,0.5
set ylabel offset 0,-0.5 '{/Helvetic=20 Time (s)}'
set format x ''
set format y '%g'
plot dir.'tumbling_results.csv' skip 1 using 1:2 w lp lw 6 lc 'black' title 'Model',\
     dir.'tumbling_results.csv' skip 1 using 1:3 w lp lw 6 lc 'red' title 'Analytical',\
     dir.'tumbling_results.csv' skip 1 using 1:4 w lp lw 6 lc 'blue' title 'Analytical eff.'

set key top right font 'Helvetic,16'
set size 1,0.5
set origin 0.0,0.0
set logscale y
set format x '%g'
set format y '%g'
set ylabel '{/Helvetic=20 Abs. error (%)}'
plot dir.'tumbling_results.csv' skip 1 using 1:7 w lp lw 6 lc 'red' title 'Analytical',\
     dir.'tumbling_results.csv' skip 1 using 1:9 w lp lw 6 lc 'blue' title 'Analytical eff.'

unset multiplot