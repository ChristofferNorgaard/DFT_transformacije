set terminal pdf size 14cm,20cm enhanced font 'Verdana,10'
set output 'bach.pdf'

set multiplot layout 3,1

# Original Gaussian
set title "Izvirna Gaussova funkcija"
set xlabel "x"
set ylabel "f(x)"
set grid
plot 'gaussian_original.dat' using 1:2 with lines lw 2 lc rgb "blue" title "Gaussova funkcija"

# Fourier Transform (magnitude)
set title "Fourierjeva transformacija (magnituda)"
set xlabel "k (valovno število)"
set ylabel "|F(k)|"
set grid
plot 'gaussian_ft.dat' using 1:2 with lines lw 2 lc rgb "red" title "Magnituda FT"

# Reconstructed signal
set title "Rekonstruirana funkcija (inverzna FT)"
set xlabel "x"
set ylabel "f(x)"
set grid
plot 'gaussian_original.dat' using 1:2 with lines lw 2 lc rgb "blue" title "Izvirna", \
     'gaussian_reconstructed.dat' using 1:2 with lines lw 2 lc rgb "green" dashtype 2 title "Rekonstruirana"

unset multiplot
