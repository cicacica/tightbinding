#!/usr/bin/gnuplot
#set term postscript eps enhanced color

set ylabel "E(k)"
#set key outside 
unset key
set style line 1 lt rgb "red" lw 1
set style line 2 lt rgb "violet" lw 1
set style line 3 lt rgb "green" lw 1
set style line 4 lt rgb "blue" lw 1
set xrange [0:3.1416]
set size 0.5,1

#set output "p100.ps"
set xlabel "(0,0,0)(PI/A,0,0)"
plot 'b100-1.dat' u 1:2 w l ls 1
#     for[col=2:9] 'b100-2.dat' u 1:col w l ls 2,\
#     for[col=2:28] 'b100-3.dat' u 1:col w l ls 3,\
#     for[col=2:65] 'b100-4.dat' u 1:col w l ls 4


