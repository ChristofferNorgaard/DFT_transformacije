if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'okno.png'
}
if(ARG1 eq "pdf") {
    set terminal pdf size 14cm,10cm enhanced font 'Verdana,10'
    set output 'okno.pdf'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'okno.tex'
}

set multiplot layout 2,2
set key off
# Brez okna
set title "Brez okna (diskontinuiteta)"
set xlabel "x"
set ylabel "y"
set grid
plot 'window_none.dat' u 1:2 w l lw 2 lc rgb "blue"

# Pravokotno okno
set title "Pravokotno okno"
set xlabel "x"
set ylabel "y"
set grid
plot 'window_rect.dat' u 1:2 w l lw 2 lc rgb "red"

# Hannovo okno
set title "Hannovo okno"
set xlabel "x"
set ylabel "y"
set grid
plot 'window_hann.dat' u 1:2 w l lw 2 lc rgb "green"

# Blackman-Harrisovo okno
set title "Blackman-Harrisovo okno"
set xlabel "x"
set ylabel "y"
set grid
plot 'window_blackman.dat' u 1:2 w l lw 2 lc rgb "purple"

unset multiplot
