############
##### stats.R
#####    - code to reproduce statistical tests reported in:
#####       Jolly and Buckley (in review) "Light regulates plant water loss via leaf airspace humidity"
#####

library(dplyr)
library(lme4)
library(emmeans)

# setwd("G:/Shared drives/Buckley Lab/helox data/helox light ms/code and data")
y <- read.csv("proc_data.csv")

## exclude dark point from dark-R-RB expt (16 Dec 26) from these analyses; will reload separately for counterfactual analysis (fig 4)
y <- subset(y, light != "dark") 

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

##### blue light added to saturating red light
yb <- y %>% filter(light=="RL" | light=="RLBL") %>% 
  mutate(expt="BL", satRL=ifelse(light=="RL",1,0))



###################################################
##### giw vs RL intensity
m <- lmer(log(giw) ~ light + (1|datecode), data=yr)
summary(m)
shapiro.test(resid(m))
emmeans(m, pairwise ~ light)



###################################################
##### giw vs DCMU 
yc. <- left_join(subset(yc, light=="RL1500 + water")[,c("datecode", "giw")], 
                 subset(yc, light=="RL1500 + DCMU")[,c("datecode", "giw")], 
                 by="datecode")
t.test(yc.$giw.x, yc.$giw.y, paired=T, alternative="greater")



###################################################
##### giw vs BL
yb. <- left_join(subset(yb, light=="RL")[,c("datecode", "giw")], 
                 subset(yb, light=="RLBL")[,c("datecode", "giw")], 
                 by="datecode")
t.test(yb.$giw.x, yb.$giw.y, paired=T, alternative="less")


###################################################
###### gsw/giw ratio: 100 vs 1500 RL
yr <- yr %>% group_by(datecode) %>% mutate(gsw.giw = 2*gsn.corr/giw) ## gsn.corr is a single-surface value
yr. <- left_join(subset(yr, light=="RL100")[,c("datecode", "gsw.giw")], 
                 subset(yr, light=="RL1500")[,c("datecode", "gsw.giw")], 
                 by="datecode")
t.test(yr.$gsw.giw.x, yr.$gsw.giw.y, paired=T, alternative="less")

###################################################
###### gsw/giw ratio: 1500 RL vs 1500 RL + BL
yb <- yb %>% group_by(datecode) %>% mutate(gsw.giw = 2*gsn.corr/giw) ## gsn.corr is a single-surface value
yb. <- left_join(subset(yb, light=="RL")[,c("datecode", "gsw.giw")], 
                 subset(yb, light=="RLBL")[,c("datecode", "gsw.giw")], 
                 by="datecode")
t.test(yb.$gsw.giw.x, yb.$gsw.giw.y, paired=T, alternative="greater")


###################################################
####### E and A vs BL
yb. <- left_join(subset(yb, light=="RL")[,c("datecode", "En", "An")], 
                 subset(yb, light=="RLBL")[,c("datecode", "En", "An")], 
                 by="datecode")
t.test(yb.$En.x, yb.$En.y, paired=T, alternative="less")
t.test(yb.$An.x, yb.$An.y, paired=T, alternative="less")

