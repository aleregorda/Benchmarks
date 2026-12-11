set term pdfcairo size 20,12 enhanced transparent
set grid
dir="./"
set output './extracted_parameters.pdf'
set key bottom right font 'Helvetic,16'
set datafile separator ","
set xtics auto font 'Helvetic,20'
set ytics auto font 'Helvetic,16'
wrap180(x) = x - 180.0 * floor((x + 90.0) / 180.0)

set multiplot

set size 0.5,0.2
set origin 0.0,0.8
set ylabel offset 0,-0.5 '{/Helvetic=20 R}'
set format x ''
set format y '%g'
plot dir.'extracted_parameters.csv' skip 2 using 1:12 w l lw 6 lc 'black' notitle

set size 0.5,0.2
set origin 0.5,0.8
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 Spin/Strain rate (1/s)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:7 w l lw 6 lc 'black' title 'Strain rate',\
     dir.'extracted_parameters.csv' skip 2 using 1:8 w l lw 6 dt 2 lc 'red' title 'Spin'

set size 0.5,0.2
set origin 0.0,0.6
set format x ''
set format y '%g'
unset logscale y
set ylabel '{/Helvetic=20 Theta_e/Theta_R unwrapped (°)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:9 w l lw 6 lc 'black' title 'Theta_e',\
     dir.'extracted_parameters.csv' skip 2 using 1:10 w l lw 6 dt 2 lc 'red' title 'Theta_R'

set size 0.5,0.2
set origin 0.5,0.6
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 Theta (°)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:2 w l lw 6 lc 'black' title 'Theta_e',\
     dir.'extracted_parameters.csv' skip 2 using 1:4 w l lw 6 dt 2 lc 'red' title 'Theta_P',\
     dir.'extracted_parameters.csv' skip 2 using 1:3 w l lw 6 dt 2 lc 'blue' title 'Theta_R'

set size 0.5,0.2
set origin 0.0,0.4
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 {/Symbol D}theta_R unwrapped (°)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:(($9-$10)) w l lw 6 lc 'black' notitle

set size 0.5,0.2
set origin 0.5,0.4
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 {/Symbol D}theta (°)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:(wrap180($2-$3)) w l lw 6 lc 'black' title 'dtheta_R',\
     dir.'extracted_parameters.csv' skip 2 using 1:(wrap180($2-$4)) w l lw 6 dt 2 lc 'red' title 'dtheta_P'

set size 0.5,0.2
set origin 0.0,0.2
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 r(t)/W_k}'
plot dir.'extracted_parameters.csv' skip 2 using 1:13 w l lw 6 lc 'black' title 'Spin/Strain rate ratio (r(t))',\
     dir.'extracted_parameters.csv' skip 2 using 1:14 w l lw 6 dt 2 lc 'red' title 'Vorticity (W_k)'

set size 0.5,0.2
set origin 0.5,0.2
set format x ''
set format y '%g'
set ylabel '{/Helvetic=20 Angular velocity (1/s)}'
plot dir.'extracted_parameters.csv' skip 2 using 1:11 w l lw 6 lc 'black' notitle

set size 0.5,0.2
set origin 0,0.0
set format x '%g'
set format y '%g'
set ylabel '{/Helvetic=20 Pressure}'
plot dir.'extracted_parameters.csv' skip 2 using 1:19 w l lw 6 lc 'black' notitle

set size 0.5,0.2
set origin 0.5,0.0
set format x '%g'
set format y '%g'
set ylabel '{/Helvetic=20 Axes ratio}'
plot dir.'extracted_parameters.csv' skip 2 using 1:18 w l lw 6 lc 'black' notitle

unset multiplot