reset
set log x
set log x2
set log y

set format x "10^{%L}"
set format x2 "10^{%L}"
set format y "10^{%L}"
set format y2 "10^{%L}"

set ytics 1e-8, 10,1e2
set y2tics 0, 0.2
set xtics 0, 0.2
set x2tics 1e-2, 10,1

#set 

pl [.0001:100][1e-8:1e2]x
