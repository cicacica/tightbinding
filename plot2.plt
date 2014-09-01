#!/usr/bin/gnuplot
#set term postscript eps enhanced color

set ylabel "E(k)"
#set key outside 
unset key
set xrange [0:3.142]
set yrange [0:3.142]
set isosample 20
set ticslevel 0
#set output "p110.ps"
set xlabel "kx"
set ylabel "ky"
set zlabel "e(k)"
set view 80,95

set style line 1 lt rgb "red" lw 1
set style line 2 lt rgb "violet" lw 1
set style line 3 lt rgb "green" lw 1
 
splot 'b110-1.dat' u 1:2:3 w l ls 1,\
     for[col=3:9] 'b110-2.dat' u 1:2:col w l ls 2 ,\
     for[col=3:28] 'b110-3.dat' u 1:2:col w l ls 3  



