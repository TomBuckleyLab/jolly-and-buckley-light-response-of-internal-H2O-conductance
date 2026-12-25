############
##### counterfactual.R
#####    - code to generate counterfactual analysis used for Figure 4 in:
#####       Jolly and Buckley (in review) "Light regulates plant water loss via leaf airspace humidity"
#####    - note: the raw figure generated here was annotated in Illustrator to produce Figure 4. 
#####    -       see Figure 4.ai for the complete figure
#####

library(ggplot2)
library(dplyr)


##### load in processed data
# setwd("G:/Shared drives/Buckley Lab/helox data/helox light ms/code and data")
y <- read.csv("proc_data.csv")

setwd("figs") ## raw fig will be output here

### isolate the experiment with three points (dark, saturating RL, sat RL + 15 umol BL)
d <- y %>% filter(datecode == "202612161804") 


### get values corresponding to each state
E.d = 1000*d$En[d$light=="dark"] ## transpiration rate in darkness; convert from mol m-2 s-1 to mmol m-2 s-1
E.r = 1000*d$En[d$light=="RL"] ## sat RL
E.b = 1000*d$En[d$light=="RLBL"] ## sat RL + 15 BL

giw.d = d$giw[d$light=="dark"] ## internal conductance
giw.r = d$giw[d$light=="RL"]
giw.b = d$giw[d$light=="RLBL"]

gsw.d = d$gsn.corr[d$light=="dark"] ## stomatal conductance
gsw.r = d$gsn.corr[d$light=="RL"]
gsw.b =d$gsn.corr[d$light=="RLBL"]

## get other parameters
sr = d$sr[1] ## stomatal ratio
gb2 = d$gb2[1] ## whole-leaf boundary layer conductance
gc = d$gc[1] ## single-surface cuticular conductance
wsym = 1000*mean(d$wsym) ## water vapor mole fraction equivalent to symplastic water potential; convert to mmol/mol
wa = 1000*mean(d$wan) ## ambient
wsat = 1000*mean(d$wsn) ## saturated

##### calculate total conductances (defined here as the conductance from the symplast [in vapor phase terms]
#####   to the ambient environment)
####   note gsw is one-sided, as is gc; gb2 is two-sided, as is giw

### state in saturating RL
gsa1.r <- 1/((2/giw.r + 1/gsw.r)*(1/gc)/(2/giw.r + 1/gsw.r + 1/gc) + 2/gb2) ## abaxial surface
gsa2.r <- 1/((2/giw.r + 1/(sr*gsw.r))*(1/gc)/(2/giw.r + 1/(sr*gsw.r) + 1/gc) + 2/gb2) ## adaxial surface
gsa.r <- gsa1.r + gsa2.r ## total

## state in RL if giw had remained at its value in darkness
gsa1.r.nr <- 1/((2/giw.d + 1/gsw.r)*(1/gc)/(2/giw.d + 1/gsw.r + 1/gc) + 2/gb2)
gsa2.r.nr <- 1/((2/giw.d + 1/(sr*gsw.r))*(1/gc)/(2/giw.d + 1/(sr*gsw.r) + 1/gc) + 2/gb2)
gsa.r.nr <- gsa1.r.nr + gsa2.r.nr

## state in BL
gsa1.b <- 1/((2/giw.b + 1/gsw.b)*(1/gc)/(2/giw.b + 1/gsw.b + 1/gc) + 2/gb2)
gsa2.b <- 1/((2/giw.b + 1/(sr*gsw.b))*(1/gc)/(2/giw.b + 1/(sr*gsw.b) + 1/gc) + 2/gb2)
gsa.b <- gsa1.b + gsa2.b

## state in BL if giw had remained at its value in RL
gsa1.b.nr <- 1/((2/giw.r + 1/gsw.b)*(1/gc)/(2/giw.r + 1/gsw.b + 1/gc) + 2/gb2)
gsa2.b.nr <- 1/((2/giw.r + 1/(sr*gsw.b))*(1/gc)/(2/giw.r + 1/(sr*gsw.b) + 1/gc) + 2/gb2)
gsa.b.nr <- gsa1.b.nr + gsa2.b.nr

## state in BL if giw had remained at its value in darkness
gsa1.b.nr2 <- 1/((2/giw.d + 1/gsw.b)*(1/gc)/(2/giw.d + 1/gsw.b + 1/gc) + 2/gb2)
gsa2.b.nr2 <- 1/((2/giw.d + 1/(sr*gsw.b))*(1/gc)/(2/giw.d + 1/(sr*gsw.b) + 1/gc) + 2/gb2)
gsa.b.nr2 <- gsa1.b.nr2 + gsa2.b.nr2


## calculate actual and counterfactual values
##  (calculated 'actual' values will differ very slightly from the values measured at each point,
##   because we're doing these calculations treating everything else as constant,
##   when in fact temperature (and wsat, and hence wsym) actually were never quite perfectly constant)

## intercellular water vapor mole fraction in darkness
wi.d <- wsym - E.d/giw.d

## counterfactual E for state in RL, if giw had remained at its value in darkness
E.r.nr <- (E.r/gsa.r)*gsa.r.nr ## counterfactual E; nr=no response of giw
wi.r <- wsym - E.r/giw.r ## actual wi
wi.r.nr <- wsym - E.r.nr/giw.d ## counterfactual wi; uses giw from darkness

## counterfactual for state in BL, if giw had responded to RL but remained at its value in RL
E.b.nr <- (E.b/gsa.b)*gsa.b.nr
wi.b <- wsym - E.b/giw.b
wi.b.nr <- wsym - E.b.nr/giw.r ## counterfactual wi; uses giw from RL

## counterfactual for state in BL if giw had not responded to either RL or BL but remained at its value in darkness
E.b.nr2 <- (E.b/gsa.b)*gsa.b.nr2
wi.b.nr2 <- wsym - E.b.nr2/giw.d ## counterfactual wi; uses giw from darkness

## assemble the numbers for plotting
y <- data.frame(matrix(nrow=5, ncol=3))
colnames(y) <- c("E", "w", "trt")
y$E <- c(E.d, E.r.nr, E.b.nr2, E.b.nr, E.b)
y$w <- c(wi.d, wi.r.nr, wi.b.nr2, wi.b.nr, wi.b)
y$trt <- c("dark", "sr", "srb", "srb.ir", "srb.irb") ## sr=gsw resp to RL; srb.ir=gsw resp to RL and BL, giw resp only to RL; etc
y$trt <- factor(y$trt, levels=c("dark", "sr", "srb", "srb.ir", "srb.irb"))

ggplot() +
  geom_point(data=y, aes(x=w, y=E, color=trt, shape=trt, fill=trt), size=3.5)+
  scale_shape_manual(values=c(21,21,21,21,21))+
  scale_color_manual(values=c("black", "red", "blue", "red", "blue"))+
  scale_fill_manual(values=c("black", "white", "white", "red", "blue"))+
  scale_x_continuous(expand=c(0,0), limits=c(wa,wsat))+
  scale_y_continuous(expand=c(0,0), limits=c(0,10))+ 
  theme_bw() + guides(shape="none", color="none", fill="none") + 
  theme(panel.grid=element_blank(), axis.text.x = element_text(size=7), axis.text.y = element_text(size=7))+
  ylab("") + xlab("") 
ggsave("fig4.png", dpi=1000, units="in", width=3.3, height=3)
