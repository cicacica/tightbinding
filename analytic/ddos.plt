#!/usr/bin/gnuplot
set term postscript eps enhanced color

set ylabel "delta n(e)"
#set key outside 
#unset key
set style line 1 lt rgb "red" lw 3
set style line 2 lt rgb "violet" lw 3
set style line 3 lt rgb "green" lw 3
set style line 4 lt rgb "blue" lw 3
set style line 5 lt rgb "brown" lw 3
set yrange [-0.05:0.05]
set output "ddos.ps"
set xlabel "|R|"
set xzeroaxis lw 1

plot 'dn.dat' u 1:2 w l smooth unique ls 1 t "e = -0.5",\
    '' u 1:3 w l smooth unique ls 2 t "e = 0.0",\
    '' u 1:4 w l smooth unique ls 3 t "e = 0.5",\
    '' u 1:5 w l smooth unique ls 4 t "e = 1.0",\
    '' u 1:6 w l smooth unique ls 5 t "e = 2.0"

unset output

