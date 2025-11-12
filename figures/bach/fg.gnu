if(ARG1 eq "pdf") {
    set terminal pdf size 28cm,20cm enhanced font 'Verdana,10'
    set output 'bach.pdf'
}
else {
    set terminal epslatex size 28cm,20cm
    set output 'bach.tex'
}

set multiplot layout 3,2

# Bach 882 Hz
set title "Bach - 882 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_882_spectrum.dat' with lines lw 2 lc rgb "blue" notitle

# Bach 1378 Hz
set title "Bach - 1378 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_1378_spectrum.dat' with lines lw 2 lc rgb "red" notitle

# Bach 2756 Hz
set title "Bach - 2756 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_2756_spectrum.dat' with lines lw 2 lc rgb "green" notitle

# Bach 5512 Hz
set title "Bach - 5512 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_5512_spectrum.dat' with lines lw 2 lc rgb "orange" notitle

# Bach 11025 Hz
set title "Bach - 11025 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_11025_spectrum.dat' with lines lw 2 lc rgb "purple" notitle

# Bach 44100 Hz
set title "Bach - 44100 Hz vzorčenje"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot 'Bach_44100_spectrum.dat' with lines lw 2 lc rgb "brown" notitle

unset multiplot
