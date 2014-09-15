#!/usr/bin/gnuplot
set term postscript eps enhanced color

set ylabel "Rho(E)"
#set key outside 
unset key
set style line 1 lt rgb "red" lw 3
set style line 2 lt rgb "violet" lw 3
set style line 3 lt rgb "green" lw 3
set style line 4 lt rgb "blue" lw 3
set xrange [-2:6]

set output "dos.ps"
set xlabel "E"
plot for[col=2:17]'dos.dat' u 1:col w l smooth unique
unset output

