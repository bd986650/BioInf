# Start PyMOL in this directory and run: @recreate.pml
# Coordinates are already transformed by MMLigner. No additional fitting.
reinitialize
load overlay.pdb, comparison
hide everything, all
show cartoon, all
color cyan, chain A
color magenta, chain B
bg_color white
set ray_opaque_background, 1
set antialias, 2
orient all
zoom all, 4
save comparison.pse
png overlay.png, width=1800, height=1400, dpi=180, ray=1
turn y, 90
png overlay_rotated.png, width=1800, height=1400, dpi=180, ray=1
