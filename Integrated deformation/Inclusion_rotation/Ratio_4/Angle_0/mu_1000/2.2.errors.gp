set term pdfcairo size 10,8 enhanced transparent
set grid
dir="./"
set output './errors.pdf'
set key bottom right font 'Helvetic,16'
set datafile separator ","
set xtics auto font 'Helvetic,20'
set ytics auto font 'Helvetic,16'

set multiplot

set size 1,0.33
set origin 0.0,0.66
set ylabel offset 0,-0.5 '{/Helvetic=20 Theta_R (°)}'
set format x ''
set format y '%g'
plot dir.'extracted_parameters.csv' skip 2 using 1:17 w l lw 6 lc 'black' title 'Model',\
     dir.'extracted_parameters.csv' skip 2 using 1:16 w l lw 6 dt 2 lc 'red' title 'Analytical'

set size 1,0.33
set origin 0.0,0.33
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 Angular velocity (1/s)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:11 w l lw 6 lc 'black' title 'Model',\
     dir.'extracted_parameters.csv' skip 2 using 1:15 w l lw 6 dt 2 lc 'red' title 'Analytical'

set size 1,0.33
set origin 0.0,0.0
set format x '%g'
set format y '%g'
set ylabel '{/Helvetic=20 Axes ratio}'
plot dir.'extracted_parameters.csv' skip 2 using 1:18 w l lw 6 lc 'black' title 'Model',\
     2.0 w l lw 6 dt 2 lc 'red' title 'Analytical'

unset multiplot