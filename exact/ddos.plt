#!/usr/bin/gnuplot
set terminal postscript eps enhanced color font 'Helvetica,15'

#set key outside 
#unset key
set style line 1 lt rgb "red" lw 3
set style line 2 lt rgb "violet" lw 3
set style line 3 lt rgb "green" lw 3
set style line 4 lt rgb "blue" lw 3
set style line 5 lt rgb "brown" lw 3
set yrange [-0.00005:0.00005]
set output "ddos.eps"
set xlabel "|R|"
set ylabel "n^0(R) - n(R)"
set size 1,0.7
set xzeroaxis lt 0 

k_f = pi/2
psi = 3*pi/5

dN(x) = cos(2*k_f*x+psi)/(x*x)

plot 'dn.dat' u 1:2 w l smooth unique ls 1 t "e = 2",\
      dN(x) t "analytic" ls 2
#    '' u 1:3 w l smooth unique ls 2 t "e = 0.0",\
#    '' u 1:4 w l smooth unique ls 3 t "e = 0.5",\
#    '' u 1:5 w l smooth unique ls 4 t "e = 1.0",\
#    '' u 1:6 w l smooth unique ls 5 t "e = 2.0"

unset output

