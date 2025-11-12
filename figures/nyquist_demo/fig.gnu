# Gnuplot script to plot functions with sampling points

# --- Basic Setup ---
# Set the output to a PNG image file

if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'sampeling.png'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'sampeling.tex'
}

# --- Graph Aesthetics ---
# Set titles and labels
set title "Ilustracija Nyquistovega vzorčenja"
set xlabel "x"
set ylabel "y"

# Add a grid for better readability
set grid

# --- Axis Configuration ---
# Set the range for the x and y axes
set xrange [-2.5*pi:2.5*pi]
set yrange [-1.5:1.5]

# Set the x-axis tics to be multiples of pi
set xtics ('-2π' -2*pi, '-π' -pi, '0' 0, 'π' pi, '2π' 2*pi)

# Place the legend (key) in the top right corner
set key top right

# --- Line and Point Styles ---
# Style 1: Dotted black line for the main functions
set style line 1 lc rgb "black" lt 2 dt 2 lw 1.5
set style line 2 lc rgb "black" lt 2 dt solid lw 1.5

# Style 2: Blue filled circles for the sampling points
set style line 3 lc rgb "blue" pt 7 ps 1.5

# --- Data for Sampling Points ---
# Create an in-line data block named '$sampling_points'.
# This block holds the x-coordinates where the points will be placed.

# --- Plotting Command ---
# Plot the functions and the sampling points
array A[5]
do for [i=1:5] { A[i] = pi*(i-3) }
plot \
    0 with lines ls 2 title "y=0", \
    sin(x) with lines ls 1 title "sin(x)", \
    sin(2*x) with lines ls 1 title "sin(2x)", \
    A using 2:(0) with point ls 3 title "Vzročne točke"

# Unset the output to properly close the file
set output
