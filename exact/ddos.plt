#!/usr/bin/gnuplot
set terminal postscript eps enhanced color font 'Helvetica,15'

set style line 1 lc rgb '#0060ad' lt 1 lw 2 pt 2 pi -1 ps 1.5
set pointintervalbox 2
set style line 2 lt rgb "violet" lw 3
set style line 3 lt rgb "green" lw 3
set style line 4 lt rgb "blue" lw 3
set style line 5 lt rgb "brown" lw 3
set xrange [1 : 150]
set output "ddos.eps"

set xlabel "|R|"
set ylabel "n^0(R) - n(R)"
set xzeroaxis lt 0 

k_f = 1.040
psi = pi/20
dn(x) = cos(2*k_f*x+psi)/(x*x)

set multiplot layout 2,1
set yrange [-0.00005:0.00005]
plot 'dn.dat' u 1:2 w points ls 1 t "e =-0.50613",\
     '' u 1:2 w l smooth unique ls 1 notitle
          
set yrange [-0.05:0.05]     
plot   dn(x) t "analytic" ls 2


