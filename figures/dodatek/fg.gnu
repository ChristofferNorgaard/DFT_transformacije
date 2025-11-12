if(ARG1 eq "pdf") {
    set terminal pdf size 28cm,20cm enhanced font 'Verdana,10'
    set output 'udarci.pdf'
}
else {
    set terminal epslatex size 28cm,20cm
    set output 'udarci.tex'
}

set multiplot layout 3,2

# Bach 882 Hz
set title "5. poizkus - Previden udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '1_spectrum.dat' with lines lw 2 lc rgb "blue" notitle



# Bach 5512 Hz
set title "1. poizkus - Močen udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '1n_spectrum.dat' with lines lw 2 lc rgb "orange" notitle

# Bach 1378 Hz
set title "6. poizkus - Previden udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '2_spectrum.dat' with lines lw 2 lc rgb "red" notitle

# Bach 11025 Hz
set title "2. poizkus - Močen udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '2n_spectrum.dat' with lines lw 2 lc rgb "purple" notitle

# Bach 2756 Hz
set title "7. poizkus - Previden udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '3_spectrum.dat' with lines lw 2 lc rgb "green" notitle


# Bach 44100 Hz
set title "3. poizkus - Močen udarec"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid
set xrange [0:1000]
plot '3n_spectrum.dat' with lines lw 2 lc rgb "brown" notitle

unset multiplot
