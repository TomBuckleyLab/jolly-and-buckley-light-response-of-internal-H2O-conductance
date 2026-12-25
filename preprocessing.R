############
##### preprocessing.R
#####    - code to process output files from gas exchange system used in
#####    - Jolly and Buckley (in review) "Light regulates plant water loss via leaf airspace humidity"
#####    - 


library(dplyr)
library(lubridate)

### try_gs():
###
###  -takes input values of gasx variables
###    (En, Eh, gb1, gc1, stomatal ratio, wa and ws in helox and nitox)
###    (2nd arg is input vector iv = c(En, Eh, gb1, gc1, sr, wa, waprime, ws, wsprime))
###    as well as an 'input' estimate of stomatal conductance (gsin, first arg; nb this is one-sided abaxial gs)
###    and uses them to compute intercellular relative humidity (h),
###    then recalculates stomatal conductance ('output', gsout) from h,
###    and returns a vector containing 6 items:
###    (1) the squared difference between gsin and gsout,
###    (2-6) gsout itself, h, updated phi (gc1/gs), updated gamma (gs/gb1), and eta (gtwhelox/gtwnitox)
###  -optional args are the ratio of phi in helox and nitox (default = 1/2.33, assumes cuticular tpt is not gas diffusion)
###    and ratio of gamma in helox and nitox (default = 1.47, based on our chamber)
###  -calls calculate_gs() to get gs given gt, gb, gc
###  -is called by try_gs_err(), a dummy wrapper that returns only the squared error
###  -in the main calculation loop, optimize() minimizes the squared error in order to find the gs
###    that satisfies the system
###
try_gs <- function(gsin, iv, phiprime_phi = 1/2.33, gammaprime_gamma = 1.47) {
  ## extract inputs from input vector
  En = iv[1]
  Eh = iv[2]
  gb1 = iv[3]
  gc1 = iv[4]
  sr = iv[5]
  wa = iv[6]
  waprime = iv[7]
  ws = iv[8]
  wsprime = iv[9]
  
  ## estimate phi and gamma from gsin
  phi = gc1/gsin
  gamma = gsin/gb1
  
  ## calculate phi and gamma in helox
  phiprime = phi*phiprime_phi
  gammaprime = gamma*gammaprime_gamma
  
  ## calculate eta (ratio of gtw in helox/nitox)
  etanum = (1 + phiprime)/(gammaprime*(1 + phiprime) + 1) + (sr + phiprime)/(gammaprime*(sr + phiprime) + 1)
  etadenom = (1 + phi)/(gamma*(1 + phi) + 1) + (sr + phi)/(gamma*(sr + phi) + 1)
  eta = (En/Eh)*2.33*etanum/etadenom
  
  ## solve for h using quadratic
  q2 = (eta - 1)*wsprime*ws
  q1 = 2*(ws - eta*wsprime) + (eta + 1)*(wsprime*wa - ws*waprime)
  q0 = 2*(eta*waprime - wa) - (eta - 1)*wa*waprime
  h = (0.5/q2)*(-q1 - sqrt(q1*q1 - 4*q2*q0))
  
  ## recalculate gtw from h, then recalculate gs, phi and gamma
  gtout = En*(1 - 0.5*(h*ws + wa))/(h*ws - wa)
  gsout = calculate_gs(gtout, gb1, gc1, sr)
  phi = gc1/gsout
  gamma = gsout/gb1
  
  return(c((gsin - gsout)^2,
           gsout, h, phi, gamma, eta))
}

### try_gs_err():
###
###  -dummy wrapper for try_gs() that return only the first element of the return vector
###   (namely the squared difference between gsin and gsout)
###  -needed for optimize()
try_gs_err <- function(gsin, iv, phiprime_phi = 1/2.33, gammaprime_gamma = 1.47) {
  try_gs(gsin, iv, phiprime_phi, gammaprime_gamma)[1]
}  

### calculate_gs():
###
###  -invert eqn for gtw as f of gs, gb, gc, to calculate gs from gt, gb, gc
###  -gb, gc and gs here are one-sided values; gs specifically is abaxial
###  - sr is stomatal ratio (defined here as gs_adaxial/gs_abaxial)
### 
calculate_gs <- function(gt, gb1, gc1, sr) {
  y = gt/gb1
  x = gc1 + gb1
  q2 = sr*(2 - y)
  q1 = (sr + 1)*(gc1 + x - x*y)
  q0 = (2*gc1 - y*x)*x
  
  if(sr>0) {
    gs = (0.5/q2)*(-q1 + sqrt(q1*q1 - 4*q0*q2))
  } else {
    gs = -q0/q1    
  }
  return(gs)
}


############
############
### load in data from system (pre-pre-processed by identifying endpoints of each measurement condition
###  and recording averages for 30-60 sec before those endpoints)
###

# setwd("G:/Shared drives/Buckley Lab/helox data/helox light ms/code and data")
setwd("data")

lf <- list.files()
x <- data.frame()
for(f in lf) {
  if(substr(f, nchar(f)-12, nchar(f)) == "_procIRGA.csv") {
    xx <- read.csv(file=f)
    xx$datecode <- substr(f, nchar(f)-24, nchar(f)-13)
    xx <- xx[,c("E", "H2OS", "H2OR", "DPT", "DP2", "TleafC", "gbw", "stomatal_ratio", "datecode", "t", "HeN2_state",
                "species", "light", "co2", "temp", "water", "A_umol", "ci_umol", "CO2S")]
    x <- rbind(x,xx)
  }
}

### extract month, day, year
x$mo <- as.numeric(substr(x$datecode,5,6))
x$day <- as.numeric(substr(x$datecode,7,8))
x$year <- as.numeric(substr(x$datecode,1,4))

## decimal fraction of day
x$dayfrac <- x$t/24

## discard blank rows and any inadvertent duplicates
x <- subset(x, !is.na(t)) 
x <- x[!duplicated(as.numeric(x$datecode)*100 + x$t),] 

x$species <- toupper(x$species)
x$stomatal_ratio <- 0.64
x$gc <- 0.5*0.0032 ## from Kerstiens  

### make dataframe to contain one row per N2-He switch
y <- data.frame(matrix(nrow=nrow(x)/2, ncol=32))
colnames(y) <- c("dt", "datecode", "t", "gb2", "gc", "sr", "wsn", "wsh", "win", "wih", "wan", "wah",
                 "En", "Eh", "Tn", "Th", "gtn.est", "gsn.est", "gsn.corr", "phi", "gamma", "eta",
                 "light", "co2", "temp", 
                 "hleaf.rough", "hleaf", "psiapo", "An", "Ah", "cin", "cih")

## run calculations  
##  data are in pairs of rows: first row is measurement in nitox, next is in helox
for(p in 1:(nrow(x)/2)) { ## loop through pairs of rows
  n = p*2-1 ## row number of nitox measurement
  h = n + 1 ## row number of helox measurement
  
  ### extract various values from nitox and helox measurements
  En = x$E[n]; Eh = x$E[h] ## transpiration
  wan = 0.001*x$H2OS[n]; wah = 0.001*x$H2OS[h] ### ambient water vapor mole fraction
  Tn = x$TleafC[n]; Th = x$TleafC[h] ## leaf temperature
  wsn <- 0.0061078*exp(17.27*Tn/(237.3 + Tn)) ## saturated wvmf
  wsh <- 0.0061078*exp(17.27*Th/(237.3 + Th))
  gb=x$gbw[n] ## whole leaf boundary layer conductance
  gc=x$gc[n] ## single-surface cuticular conductance
  sr=x$stomatal_ratio[n]
  gtn.est <- En*(1 - 0.5*(wsn + wan))/(wsn - wan) ## saturation-based estimate of total conductance
  gsn.est <- calculate_gs(gtn.est, gb/2, gc, sr) ## same for stomatal. only used to initialize numerical solution for try_gs_err
  
  An = x$A_umol[n]; Ah = x$A_umol[h] ## assimilation rate
  cin = x$ci_umol[n]; cih = x$ci_umol[h] ## intercellular CO2 mole fraction
  ca = x$CO2S[n] ## ambient CO2
  
  iv=c(En, Eh, gb/2, gc, sr, wan, wah, wsn, wsh) ## create vector of input values
  o <- optimize(try_gs_err, interval=c(gsn.est, 5*gsn.est), iv=iv) ## find solution
  rvec <- try_gs(o$minimum, iv) ## calculate solution
  gsn.corr <- rvec[2] ## extract outputs from results vector: first stomatal conductance (single surface)
  hleaf <- rvec[3] ## intercellular relative humidity
  phi <- rvec[4] ## ratio of cuticular to stomatal conductances
  gamma <- rvec[5] ## ratio of stomatal to boundary layer conductances
  eta <- rvec[6] ## ratio of total conductance between helox and nitox
  
  y$dt[p] = 24*60*(x$dayfrac[h] - x$dayfrac[n]) ## time between records for nitox and helox measurements
  y$datecode[p] = x$datecode[n]
  y$t[p] <- x$t[n]
  y$gb2[p] <- gb
  y$gc[p] <- gc
  y$sr[p] <- sr
  y$wsn[p] <- wsn
  y$wsh[p] <- wsh
  y$win[p] <- hleaf*wsn ## intercellular wvmf
  y$wih[p] <- hleaf*wsn
  y$wan[p] <- wan
  y$wah[p] <- wah
  y$En[p] <- En
  y$Eh[p] <- Eh
  y$Tn[p] <- Tn
  y$Th[p] <- Th
  y$gtn.est[p] <- gtn.est
  y$gsn.est[p] <- gsn.est
  y$gsn.corr[p] <- gsn.corr
  y$phi[p] <- phi
  y$gamma[p] <- gamma
  y$eta[p] <- eta
  y$hleaf.rough[p] <- (2.33*wah - wan)/(2.33*wsh - wsn) ## back of the envelope estimate of h, ignoring gc, gb, etc
  y$hleaf[p] <- hleaf
  y$psiapo[p] <- 1e-6*log(hleaf)*8.31446*(Tn+273.15)/1.8e-5 ## apoplastic water potential
  y$light[p] <- x$light[n]
  y$co2[p] <- x$co2[n]
  y$temp[p] <- x$temp[n]
  y$An[p] <- An
  y$Ah[p] <- Ah
  y$cin[p] <- cin
  y$cih[p] <- cih
  gsc1 = gsn.corr/1.6 ## stomatal cond to CO2
  gcc = 0.2*gc ## cuticular cond to CO2: assume 20% of value for water
  gbc = gb/(2*1.37) ## bl cond to CO2
  gtc = (gsc1 + gcc)*gbc/(gsc1 + gcc + gbc) + (sr*gsc1 + gcc)*gbc/(sr*gsc1 + gcc + gbc) ## total cond to CO2
  y$cin.corr[p] <- (ca*(gtc - 0.5*En) - An)/(gtc + 0.5*En) ## corrected estimate of ci
}


## calculate % change in E between nitox and helox
y$pct.dE <- 100*(y$Eh - y$En)/y$En 

## toss helox-nitox switches that didn't keep E close enough to constant
y <- subset(y, abs(pct.dE) <= 2.5)

## keep switch with smallest-magnitude %dE for each measurement condition ("light")
y <- y %>% group_by(datecode, light) %>% mutate(min.dE = min(abs(pct.dE)))
y <- y %>% filter(abs(pct.dE) == min.dE)


## load in measurements of leaf water potential
psi <- read.csv("psi.csv")

psi$datecode.partial <- NA
for(r in 1:nrow(psi)) {
  s = strsplit(psi$date[r], "/")
  nc=nchar(s[[1]])
  mo <- ifelse(nc[1]==1, paste0("0",s[[1]][1]), s[[1]][1])
  dy <- ifelse(nc[2]==1, paste0("0",s[[1]][2]), s[[1]][2])
  yr <- s[[1]][3]
  psi$datecode.partial[r] = paste0(yr, mo, dy)
}

y$datecode.partial <- substr(y$datecode, 1, 8)
y <- left_join(y, psi[,c("datecode.partial", "psi_MPa")], by="datecode.partial")


## calculate delta-w (leaf to air water vapor mole fraction difference)
y$deltaw <- 1000*(y$win - y$wan) ## true value
y$deltaw.uncorr <- 1000*(y$wsn - y$wan) ## saturation-based value

## water vapor mole fraction equivalent to symplastic water potential
y$wsym <- y$wsn*exp(y$psi_MPa*1.8e-5/(8.314462e-6*(y$Tn + 273.15)))

## calculate giw
y$giw <- y$En/(y$wsym - y$win)

## save results. will reload in code for graphing and stats
write.csv(y, "../proc_data.csv")  

