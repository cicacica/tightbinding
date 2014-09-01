#!/usr/bin/gnuplot
#set term postscript eps enhanced color

#set key outside 
unset key
set xrange [0:3.142]
set yrange [0:3.142]
set zrange [0:3.142]
set isosample 20
set ticslevel 0
set format cb "%4.2f"
#set output "p110.ps"
set view 80,95
set xlabel "kx" offset 3, 0, 0 
set ylabel "ky" offset -5, 0, 0
set zlabel "kz" offset 2, 0, 0 
set samples 25, 25
set isosamples 50, 50
set pm3d implicit at s
set colorbox user size .03, .6 noborder

color(x,y) = 10. * (1.1 + sin((x-20.)/5.)*cos((y-20.)/10.))

set style line 1 lt rgb "red" lw 1
set style line 2 lt rgb "violet" lw 1
set style line 3 lt rgb "green" lw 1
 
splot 'b111-1.dat' u 1:2:3:4 w pm3d,\
      for[col=4:9] 'b111-2.dat' u 1:2:3:col w pm3d,\
      for[col=4:28] 'b111-3.dat' u 1:2:3:col w pm3d  


