if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'okno_DFT.png'
}
if(ARG1 eq "pdf") {
    set terminal pdf size 14cm,10cm enhanced font 'Verdana,10'
    set output 'okno_DFT.pdf'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'okno_DFT.tex'
}

set multiplot layout 2,2
# Brez okna
set title "Brez okna (diskontinuiteta)"
set xlabel "x"
set ylabel "Magnituda |F(k)|"
set grid
set logscale y
plot 'window_none_dft.dat' u 1:2 w l lw 2 lc rgb "blue" title "DFT spekter"

# Pravokotno okno
set title "Pravokotno okno"
set xlabel "x"
set ylabel "Magnituda |F(k)|"
set grid
set logscale y
plot 'window_rect_dft.dat' u 1:2 w l lw 2 lc rgb "red" title "DFT spekter"

# Hannovo okno
set title "Hannovo okno"
set xlabel "x"
set ylabel "Magnituda |F(k)|"
set grid
set logscale y
plot 'window_hann_dft.dat' u 1:2 w l lw 2 lc rgb "green" title "DFT spekter"

# Blackman-Harrisovo okno
set title "Blackman-Harrisovo okno"
set xlabel "x"
set ylabel "Magnituda |F(k)|"
set grid
set logscale y
plot 'window_blackman_dft.dat' u 1:2 w l lw 2 lc rgb "purple" title "DFT spekter"

unset multiplot
