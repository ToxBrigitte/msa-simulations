# msa-upspikes-simul.R
# Brigitte Desharnais, 2026-02-17

## Set working directory
setwd("C:/Users/brigi/OneDrive/LSJML/DAC/Method Standard Addition (MSA)/PAPER 2_MATHEMATICS")

## Load packages
library(dplyr)
library(tidyr)
library(readxl)
library(ggplot2)

## Set simulations frontiers
# Unknown concentrations to be tested
unk.conc.min <- 5
unk.conc.max <- 100
unk.conc <- seq(from = unk.conc.min, to = unk.conc.max, by = 10)
# Number of replicates
rep.min <- 1
rep.max <- 5
# Upspike schemes
upspikes.asb <- c(0.5, 1.0, 1.5)
upspikes.rec <- c(0.5, 1.0, 5.5)
# Precision (0.10 = 10% precision)
prec <- 0.10
# Number of simulations
mcm <- 50

## Import curve parameters
params <- read_excel("curve-eqn.xlsx", sheet = "Feuil1")
eqn <- nrow(params)

## Initiate results matrix
res <- matrix(nrow = 0, ncol = 9)
colnames(res) <- c("unk.real", "unk.asb.quad", "unk.asb.lin",
                   "unk.rec.quad", "unk.rec.lin", "rep", "b0", "b1", "b2")

## Run simulation
# For each unknown concentration
for(i in 1:length(unk.conc)){
  
  # For each number of replicates
  for(j in rep.min:rep.max){
    
    # For each available instrumental response equation
    for(k in 1:eqn){
      
      # For the number of simulations defined above
      for(l in 1:mcm){
        
        # Extract equation parameters
        b0 <- params$b0[k]
        b1 <- params$b1[k]
        
        # Run ASB upspike scheme
        upspikes <- upspikes.asb
        
        x.upspike <- c(0, unk.conc[i]*upspikes)
        
        x.real <- x.upspike + unk.conc[i]
        
        y.hat <- (b1*x.real) + b0
        
        x <- c()
        y <- c()
        
        # Simulate measurements
        for(m in 1:length(y.hat)){
          
          rep <- rnorm(n = j, mean = y.hat[m], sd = prec*y.hat[m])
          
          y <- c(y, rep)
          
          x <- c(x, rep(x.upspike[m], times = j))
          
        }
        
        # Linear regression
        wt <- 1/(y*y)
        
        lin <- lm(y ~ x, weights = wt)
        
        lin.par <- summary(lin)
        
        b0.l <- lin.par$coefficients[1]
        b1.l <- lin.par$coefficients[2]
        
        unk.asb.lin <- abs(-b0.l/b1.l)
        
        
        # Run recommended upspike scheme
        upspikes <- upspikes.rec
        
        x.upspike <- c(0, unk.conc[i]*upspikes)
        
        x.real <- x.upspike + unk.conc[i]
        
        y.hat <- (b1*x.real) + b0
        
        x <- c()
        y <- c()
        
        # Simulate measurements
        for(m in 1:length(y.hat)){
          
          rep <- rnorm(n = j, mean = y.hat[m], sd = prec*y.hat[m])
          
          y <- c(y, rep)
          
          x <- c(x, rep(x.upspike[m], times = j))
          
        }
        
        # Linear regression
        wt <- 1/(y*y)
        
        lin <- lm(y ~ x, weights = wt)
        
        lin.par <- summary(lin)
        
        b0.l <- lin.par$coefficients[1]
        b1.l <- lin.par$coefficients[2]
        
        unk.rec.lin <- abs(-b0.l/b1.l)
        
        
        # Compile
        
        temp <- c(unk.conc[i], unk.asb.quad, unk.asb.lin, unk.rec.quad, 
                  unk.rec.lin, j, b0, b1, b2)
        
        res <- rbind(res, temp)
        
      }
    }
  }
}

## Data analysis
res <- as_tibble(res)

# Calculate absolute error
res$err.asb.lin <- res$unk.asb.lin - res$unk.real
res$err.rec.lin <- res$unk.rec.lin - res$unk.real

# Calculate relative error
res$err.asb.lin.rel <- (res$unk.asb.lin - res$unk.real)/res$unk.real
res$err.rec.lin.rel <- (res$unk.rec.lin - res$unk.real)/res$unk.real

# Summarize for each unknwon concentration and replicate number
res.summ <- res %>% group_by(unk.real, rep) %>% 
  summarise(avg.err.asb.lin.abs = mean(err.asb.lin, na.rm = TRUE),
            avg.err.rec.lin.abs = mean(err.rec.lin, na.rm = TRUE),
            avg.err.asb.lin.rel = mean(err.asb.lin.rel, na.rm = TRUE),
            avg.err.rec.lin.rel = mean(err.rec.lin.rel, na.rm = TRUE))
