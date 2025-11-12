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

set title "Audio Spectrum"
set xlabel "Frekvenca (Hz)"
set ylabel "Magnituda"
set grid

plot 'Bach.882.wav_spectrum.dat' with lines lw 2 title "FFT Spekter"
