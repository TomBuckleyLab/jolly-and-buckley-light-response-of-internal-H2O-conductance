# jolly-and-buckley-light-response-of-internal-H2O-conductance
Code and data for manuscript describing response of symplast-to-airspace vapor conductance to light

Code is in R

R version 4.5.2 (2025-10-31 ucrt) -- "[Not] Part in a Rumble"
Platform: x86_64-w64-mingw32/x64

preprocessing.R: 
 - code to process output files from gas exchange system
 - requires data files in subdirectory "data"
 - outputs file "proc_data.csv"

plotting.R:
 - code to create raw figures used in paper
 - needs "proc_data.csv"
 - most of the figures were assembled and annotated in Illustrator
 - this code generates the "raw" figures that are embedded in the Illustrator files
 - outputs raw figure panels to subdirectory "figs"
 - one fig is output directly (ED Figure 1.png) and not annotated in Illustrator

stats.R:
 - code for basic statistical tests described in the paper
 - needs "proc_data.csv"

counterfactual.R:
 - code to do calculations of counterfactual states used to quantify the effect of the light responses of internal conductance (giw) on transpiration
 - needs "proc_data.csv"
 - outputs "fig4.png", which is used in Figure 4.ai, which outputs the complete figure, Figure 4.png

subdirectory "data"
 -  14 files named "BarryLopez_Test - ... _procIRGA.csv", containing gasx data (BarryLopez is the name of the datalogger)
 -  "psi.csv", containing leaf water potential measurements

subdirectory "figs"
 - 48 files
 - including 7 Illustrator files (ED Figure 2,3,4; Figure 1,2,3,4) which assemble and annotate raw figures, except Figure 1.ai, which is a diagram
 - 33 raw figures (EDfig2,3,4 a-..., fig2,3,4 a-...)
 - 8 output figures (Figure 1,2,3,4.png, ED Figure 1,2,3,4.png)

