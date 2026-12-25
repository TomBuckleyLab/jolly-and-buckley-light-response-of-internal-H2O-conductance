############
##### plotting.R
#####    - code to generate raw figures used in:
#####       Jolly and Buckley (in review) "Light regulates plant water loss via leaf airspace humidity"
#####    - note: in most cases, raw figures were assembled and annotated in Illustrator. 
#####    -       This code only produces the raw images that were embedded in Illustrator.
#####


library(dplyr)
library(viridis)
library(ggplot2)

##  se function
se <- function(x, na.rm=T) {
  if(na.rm) x <- na.omit(x)
  sqrt(var(x)/length(x))
}


##### load in processed data
setwd("G:/Shared drives/Buckley Lab/helox data/helox light ms/code and data")
y <- read.csv("proc_data.csv")

## exclude dark point from dark-R-RB expt (16 Dec 26) from these analyses; will reload separately for counterfactual analysis (fig 4)
y <- subset(y, light != "dark") 

setwd("figs") ## figs will be output here

### tweaks to work properly with this code
y$light <- as.character(y$light)
y$mo <- as.numeric(substr(y$datecode,5,6)) ## number of month, to easily distinguish expts
y$datecode <- as.character(y$datecode)


### subset datasets for each type of experiment
### create column identifying rows with saturating RL (levels of "light" are labelled differently in each expt)

##### red light intensity
yr <- y %>% filter(light == "RL100" | light == "RL500" | light == "RL1500") %>% 
  mutate(expt="RL", satRL=ifelse(light=="RL1500",1,0))

##### DCMU experiments on excised leaves
yc <- y %>% filter((light == "RL1500 + water" | light == "RL1500 + DCMU") & mo==9) %>% 
  mutate(expt="DCMU", satRL=ifelse(light=="RL1500 + water",1,0))

##### darkness experiments on excised leaves (comparison for DCMU)
yd <- y %>% filter((light == "RL1500 + water" | light == "dark + water") & mo==11) %>% 
  mutate(expt="dark", satRL=ifelse(light=="RL1500 + water",1,0))
yd$light[yd$light=="RL1500 + water"] <- "RL1500 + water (d)"  ## rename light factor to distinguish from same condition in DCMU expts

##### blue light added to saturating red light
yb <- y %>% filter(light=="RL" | light=="RLBL") %>% 
  mutate(expt="BL", satRL=ifelse(light=="RL",1,0))


##### recombine these so we have the expt tag and modified light factor
y <- rbind(yr, yc);
y <- rbind(y, yd);
y <- rbind(y, yb)

### calculate relativized variables
y <- y %>% group_by(datecode) %>% 
  mutate(giwrel = giw/giw[satRL==1], ### giw relative to value in saturating RL
         gswrel = gsn.corr/gsn.corr[satRL==1], ## same for gsw
         gsw.giw = 2*gsn.corr/giw, ## ratio of gsw to giw (gsn.corr is a single-surface value)
         gsw.giw.rel = gswrel/giwrel, ## ratio of value of gsw/giw to that in saturating RL
         Arel = An/An[satRL==1], ## A relative to value in sat RL
         Erel = En/En[satRL==1]) ## E relative to value in sat RL

## get means and SEs
d <- y[,c("expt", "light", "giwrel", "gswrel", "gsw.giw", "gsw.giw.rel", "Arel", "Erel")]
d.m <- d %>% group_by(expt, light) %>% summarize_all(.funs=list(mean))
d.se <- d %>% group_by(expt, light) %>% summarize_all(.funs=list(se))
for(c in 3:8) colnames(d.se)[c] <- paste0(colnames(d.se)[c], ".se")
d <- cbind(d.m, d.se[,3:8])

dr <- subset(d, expt=="RL")
dc <- subset(d, expt=="DCMU")
dd <- subset(d, expt=="dark")
db <- subset(d, expt=="BL")

### resequence light factor for plotting
dr$light <- factor(dr$light, levels=c("RL1500", "RL500", "RL100"))
dc$light <- factor(dc$light, levels=c("RL1500 + DCMU", "RL1500 + water"))
dd$light <- factor(dd$light, levels=c("dark + water", "RL1500 + water (d)"))
db$light <- factor(db$light, levels=c("RLBL", "RL"))

yr$light <- factor(yr$light, levels=c("RL1500", "RL500", "RL100"))
yc$light <- factor(yc$light, levels=c("RL1500 + DCMU", "RL1500 + water"))
yd$light <- factor(yd$light, levels=c("dark + water", "RL1500 + water (d)"))
yb$light <- factor(yb$light, levels=c("RLBL", "RL"))


############
#####
#####  Figure 2 (giw rel for RL, DCMU and BL expts)
#####
############

ggplot() +
  geom_bar(data=dr, aes(y=light, x=giwrel, width=0.7), stat="identity") +
  geom_errorbar(data=dr, aes(y=light, xmin=giwrel-giwrel.se, xmax=giwrel+giwrel.se), width=0) +
  guides(fill="none", alpha="none", color="none")+
  geom_vline(xintercept=1, linetype="dashed")+
  theme_bw() + 
  scale_x_continuous(expand=c(0,0), limits=c(0,2), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  xlab(expression(paste(italic("g")["iw"]," (relative)"))) + ylab("")# +
ggsave("fig2a.png", dpi=1000, units="in", width=2.8, height=2)

ggplot() +
  geom_bar(data=dd, aes(y=light, x=giwrel, width=0.7), stat="identity") +
  geom_errorbar(data=dd, aes(y=light, xmin=giwrel-giwrel.se, xmax=giwrel+giwrel.se), width=0) +
  guides(fill="none", alpha="none", color="none")+
  geom_vline(xintercept=1, linetype="dashed")+
  theme_bw() + 
  scale_x_continuous(expand=c(0,0), limits=c(0,2), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  xlab("") + ylab("")# +
ggsave("fig2b.png", dpi=1000, units="in", width=2.8, height=1.35)

ggplot() +
  geom_bar(data=db, aes(y=light, x=giwrel, width=0.7), stat="identity") +
  geom_errorbar(data=db, aes(y=light, xmin=giwrel-giwrel.se, xmax=giwrel+giwrel.se), width=0) +
  guides(fill="none", alpha="none", color="none")+
  geom_vline(xintercept=1, linetype="dashed")+
  theme_bw() + 
  scale_x_continuous(expand=c(0,0), limits=c(0,2), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  xlab("") + ylab("")# +
ggsave("fig2c.png", dpi=1000, units="in", width=2.8, height=1.35)




###############
#####
#####  Figure 3(gsw/giw ratio)
#####
##############

drb <- rbind(dr, db) ## both RL intensity expts and RL/RLBL expts
drb <- subset(drb, light!="RL500" & light!="RL") ## only comparing RL=100 and RL+BL to RL1500
drb$light <- factor(drb$light, levels=c("RLBL", "RL1500", "RL100"))

ggplot() +
  geom_bar(data=drb, aes(y=light, x=gsw.giw.rel, width=0.7), stat="identity") +
  geom_errorbar(data=drb, aes(y=light, xmin=gsw.giw.rel-gsw.giw.rel.se, xmax=gsw.giw.rel+gsw.giw.rel.se), width=0) +
  guides(fill="none", alpha="none", color="none")+
  geom_vline(xintercept=1, linetype="dashed")+
  theme_bw() + 
  scale_x_continuous(expand=c(0,0), limits=c(0,1.1), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank())+
  xlab(expression(paste(italic("g")["sw"],"/",italic("g")["iw"]," (relative)"))) + ylab("")# +
ggsave("fig3.png", dpi=1000, units="in", width=2.8, height=2)




##############
#####
##### Extended Data Figure 1 (overall distribution of intercellular rh)
#####
###############

fbox <- function(x) {
  r <- quantile(x, probs = c(0.1, 0.25, 0.5, 0.75, 0.9))
  names(r) <- c("ymin", "lower", "middle", "upper", "ymax")
  r
}
y$dummy <- "dummy" ## dummy column
ggplot(data=y, aes(y=hleaf, x=dummy)) +
  stat_summary(fun.data=fbox, geom="boxplot", width=0.1)+
  geom_jitter(width=0.1, size=1, color="red") +
  geom_segment(aes(x=0.95, xend=1.05, y=mean(y$hleaf), yend=mean(y$hleaf)), linetype="dashed")+
  theme_bw() + ylim(0.7,1) + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank())+
  xlab("") + ylab("intercellular relative humidity (unitless)")
ggsave("ED Figure 1.png", dpi=1000)




############
#####
#####  Extended Data Figure 2 (relative gsw, A, E)
#####
############

ggplot() + geom_bar(data=dr, aes(y=light, x=gswrel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dr, aes(y=light, xmin=gswrel-gswrel.se, xmax=gswrel+gswrel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig2a.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_bar(data=dc, aes(y=light, x=gswrel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dc, aes(y=light, xmin=gswrel-gswrel.se, xmax=gswrel+gswrel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2b.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=dd, aes(y=light, x=gswrel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dd, aes(y=light, xmin=gswrel-gswrel.se, xmax=gswrel+gswrel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2c.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=db, aes(y=light, x=gswrel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=db, aes(y=light, xmin=gswrel-gswrel.se, xmax=gswrel+gswrel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2d.png", dpi=1000, units="in", width=2, height=1.35)

ggplot() + geom_bar(data=dr, aes(y=light, x=Arel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dr, aes(y=light, xmin=Arel-Arel.se, xmax=Arel+Arel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+geom_vline(xintercept=0, linetype="solid")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(-0.1,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig2e.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_bar(data=dc, aes(y=light, x=Arel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dc, aes(y=light, xmin=Arel-Arel.se, xmax=Arel+Arel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+geom_vline(xintercept=0, linetype="solid")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(-0.1,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2f.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=dd, aes(y=light, x=Arel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dd, aes(y=light, xmin=Arel-Arel.se, xmax=Arel+Arel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+geom_vline(xintercept=0, linetype="solid")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(-0.1,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2g.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=db, aes(y=light, x=Arel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=db, aes(y=light, xmin=Arel-Arel.se, xmax=Arel+Arel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+geom_vline(xintercept=0, linetype="solid")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(-0.1,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2h.png", dpi=1000, units="in", width=2, height=1.35)

ggplot() + geom_bar(data=dr, aes(y=light, x=Erel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dr, aes(y=light, xmin=Erel-Erel.se, xmax=Erel+Erel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig2i.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_bar(data=dc, aes(y=light, x=Erel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dc, aes(y=light, xmin=Erel-Erel.se, xmax=Erel+Erel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2j.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=dd, aes(y=light, x=Erel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=dd, aes(y=light, xmin=Erel-Erel.se, xmax=Erel+Erel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2k.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_bar(data=db, aes(y=light, x=Erel), stat="identity") + scale_color_viridis_d(begin=0, end=0.8)+
  geom_errorbar(data=db, aes(y=light, xmin=Erel-Erel.se, xmax=Erel+Erel.se), width=0) + geom_vline(xintercept=1, linetype="dashed")+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,1.9), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig2l.png", dpi=1000, units="in", width=2, height=1.35)




############
#####
#####  Extended Data Figure 3 (ci, Tleaf, delta-w)
#####
############

ggplot() + geom_path(data=yr, aes(y=light, x=cin.corr, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,599), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig3a.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_path(data=yc, aes(y=light, x=cin.corr, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,599), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3b.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yd, aes(y=light, x=cin.corr, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,599), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3c.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yb, aes(y=light, x=cin.corr, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,599), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3d.png", dpi=1000, units="in", width=2, height=1.35)

ggplot() + geom_path(data=yr, aes(y=light, x=Tn, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(15,35), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig3e.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_path(data=yc, aes(y=light, x=Tn, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(15,35), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3f.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yd, aes(y=light, x=Tn, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(15,35), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3g.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yb, aes(y=light, x=Tn, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(15,35), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3h.png", dpi=1000, units="in", width=2, height=1.35)

ggplot() + geom_path(data=yr, aes(y=light, x=deltaw, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,30), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig3i.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_path(data=yc, aes(y=light, x=deltaw, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,30), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3j.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yd, aes(y=light, x=deltaw, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,30), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3k.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yb, aes(y=light, x=deltaw, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0,30), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig3l.png", dpi=1000, units="in", width=2, height=1.35)



############
#####
#####  Extended Data Figure 4 (intercellular rh)
#####
############

ggplot() + geom_path(data=yr, aes(y=light, x=hleaf, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0.7,1), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank())
ggsave("EDfig4a.png", dpi=1000, units="in", width=2, height=2)
ggplot() + geom_path(data=yc, aes(y=light, x=hleaf, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0.7,1), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig4b.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yd, aes(y=light, x=hleaf, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0.7,1), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig4c.png", dpi=1000, units="in", width=2, height=1.35)
ggplot() + geom_path(data=yb, aes(y=light, x=hleaf, group=datecode, color=datecode)) + scale_color_viridis_d(begin=0, end=0.8)+
  guides(fill="none", alpha="none", color="none")+ xlab("") + ylab("") + theme_bw() + scale_x_continuous(expand=c(0,0), limits=c(0.7,1), position="top")+ 
  theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(), axis.text.x = element_text(size=7), panel.grid = element_blank(), axis.ticks.x=element_blank())
ggsave("EDfig4d.png", dpi=1000, units="in", width=2, height=1.35)

