# Gnuplot script for DFT analysis visualization
# Run with: gnuplot plot_all.gnu

set terminal pngcairo size 1200,800 enhanced font "Arial,12"

# Plot 1: Gaussian and reconstruction
set output "gaussian_comparison.png"
set title "Gaussian Distribution: Original vs Reconstructed"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot "gaussian_input.dat" u 1:2 w l lw 2 title "Original", \
     "gaussian_reconstructed.dat" u 1:2 w l lw 2 dt 2 title "Reconstructed"

# Plot 2: Gaussian DFT
set output "gaussian_dft.png"
set title "DFT of Gaussian Distribution"
set xlabel "Frequency index k"
set ylabel "Magnitude"
plot "gaussian_dft.dat" u 1:2 w l lw 2 title "|F_k|"

# Plot 3: Periodic Gaussian
set output "periodic_gaussian.png"
set title "Periodic Gaussian"
set xlabel "x"
set ylabel "Amplitude"
plot "periodic_gaussian_input.dat" u 1:2 w l lw 2 title "Signal"

# Plot 4: Periodic Gaussian DFT
set output "periodic_gaussian_dft.png"
set title "DFT of Periodic Gaussian"
set xlabel "Frequency index k"
set ylabel "Magnitude"
set xrange [0:50]
plot "periodic_gaussian_dft.dat" u 1:2 w impulses lw 2 title "|F_k|"

# Plot 5: Periodic vs Non-periodic comparison
set output "periodic_comparison.png"
set multiplot layout 2,2
set title "Periodic Frequencies - Signal"
set xlabel "x"
set ylabel "Amplitude"
unset xrange
plot "periodic_mix_input.dat" u 1:2 w l lw 2 notitle
set title "Periodic Frequencies - DFT"
set xlabel "Frequency index k"
set ylabel "Magnitude"
set xrange [0:50]
plot "periodic_mix_dft.dat" u 1:2 w impulses lw 2 notitle
set title "Non-periodic Frequencies - Signal"
set xlabel "x"
set ylabel "Amplitude"
unset xrange
plot "nonperiodic_mix_input.dat" u 1:2 w l lw 2 notitle
set title "Non-periodic Frequencies - DFT (Leakage)"
set xlabel "Frequency index k"
set ylabel "Magnitude"
set xrange [0:50]
plot "nonperiodic_mix_dft.dat" u 1:2 w impulses lw 2 notitle
unset multiplot

# Plot 6: Aliasing
set output "aliasing.png"
set multiplot layout 1,2
set title "Signal with Frequencies Above Nyquist"
set xlabel "x"
set ylabel "Amplitude"
unset xrange
plot "aliasing_input.dat" u 1:2 w l lw 2 notitle
set title "DFT Showing Aliasing"
set xlabel "Frequency index k"
set ylabel "Magnitude"
plot "aliasing_dft.dat" u 1:2 w impulses lw 2 notitle
unset multiplot

# Plot 7: Timing analysis
set output "timing.png"
set title "DFT Computation Time vs Number of Samples"
set xlabel "N (number of samples)"
set ylabel "Time (seconds)"
set logscale xy
set grid
unset xrange
f(x) = a*x**2
fit f(x) "timing.dat" via a
plot "timing.dat" u 1:2 w lp lw 2 pt 7 ps 1.5 title "Measured", \
     f(x) w l lw 2 dt 2 title sprintf("O(N^2) fit: %.2e*N^2", a)

print "All plots created!"
print "Generated files:"
print "  - gaussian_comparison.png"
print "  - gaussian_dft.png"
print "  - periodic_gaussian.png"
print "  - periodic_gaussian_dft.png"
print "  - periodic_comparison.png"
print "  - aliasing.png"
print "  - timing.png"
