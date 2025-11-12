if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'nyquist.png'
}
if(ARG1 eq "pdf") {
    set terminal pdf size 14cm,10cm enhanced font 'Verdana,10'
    set output 'nyquist.pdf'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'nyquist.tex'
}

set multiplot layout 2,1

# Zgornji graf - originalna funkcija
set title "Originalna funkcija: cos(x) + cos(10x)"
set xlabel "x"
set ylabel "f(x)"
set grid
set samples 1000
plot [0:2*pi] cos(x) + cos(10*x) w l lw 2 title "Zvezna funkcija", \
     'nyquist_undersample.dat' w p pt 7 ps 1 lc rgb "red" title "N=10", \
     'nyquist_correct.dat' w p pt 7 ps 0.7 lc rgb "green" title "N=20"

# Spodnji graf - DFT spekter
set title "DFT spekter (magnituda)"
set xlabel "Frekvenca k"
set ylabel "|F(k)|/N"
set grid
plot 'nyquist_undersample_dft.dat' u 1:2 w lp lw 2 pt 7 ps 1 lc rgb "red" title "Premalo vzorcev (N=10)", \
     'nyquist_correct_dft.dat' u 1:2 w lp lw 2 pt 7 ps 0.7 lc rgb "green" title "Zadosti vzorcev (N=20)"

unset multiplot
