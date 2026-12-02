# Courbe de convergence du cas 2 (figure du rapport)
# Depuis le dossier rapport/ :  gnuplot figures/convergence.gnu
# Données : ../partie2_sequentiel/erreur_cas2.dat (colonnes : dx dy dt Nx Ny nb_pas erreur_max)
set terminal pdfcairo size 5in,3.6in enhanced font ',11'
set output 'figures/convergence.pdf'
set logscale xy
set format y '10^{%L}'
set xlabel 'h'
set ylabel 'erreur max'
set key top left box opaque
set grid
set xrange [0.005:0.15]
set yrange [1e-7:1e-3]
plot '../partie2_sequentiel/erreur_cas2.dat' using 1:7 with linespoints pt 7 lw 2 title 'cas 2 : sin(x)+cos(y)', \
     8.1e-3*x**2 with lines dashtype 2 lc 'black' title 'pente 2'
unset output
