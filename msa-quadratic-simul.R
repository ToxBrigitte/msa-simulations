### msa-quadratic-simul.R
### Brigitte Desharnais, 2026-02-17

## Set working directory
setwd("C:/Users/INSERT_HERE")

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
# Upspike scheme
upspikes <- c(0.5, 1.0, 1.5)
# Precision (0.10 = 10%)
prec <- 0.10
# Number of simulations
mcm <- 50

## Import curve parameters
params <- read_excel("curve-eqn.xlsx", sheet = "Feuil1")
eqn <- nrow(params)

## Initiate results matrix
res <- matrix(nrow = 0, ncol = 7)
colnames(res) <- c("unk.real", "unk.lin", "unk.quad", "rep", "b0", "b1", "b2")

## Perform simulation
# For each unknown concentration
for(i in 1:length(unk.conc)){
  
  # For each number of replicates
  for(j in rep.min:rep.max){
    
    # For each instrument response equation
    for(k in 1:eqn){
      
      # For each simulation iteration
      for(l in 1:mcm){
      
      # Define the curve parameters
      b0 <- params$b0[k]
      b1 <- params$b1[k]
      b2 <- params$b2[k]
      
      # Define upspikes concentrations and expected signals  
      x.upspike <- c(0, unk.conc[i]*upspikes)
      
      x.real <- x.upspike + unk.conc[i]
      
      y.hat <- (b2*x.real*x.real) + (b1*x.real) + b0
      
      wt <- rep(1/(y.hat*y.hat), each = j)
      
      x <- c()
      y <- c()
      
      # Simulated measurements
      for(m in 1:length(y.hat)){
        
        rep <- rnorm(n = j, mean = y.hat[m], sd = prec*y.hat[m])
        
        y <- c(y, rep)
        
        x <- c(x, rep(x.upspike[m], times = j))
        
      }
      
      # Run linear regression 
      lin <- lm(y ~ x, weights = wt)
      
      lin.par <- summary(lin)
      
      b0.l <- lin.par$coefficients[1]
      b1.l <- lin.par$coefficients[2]
      
      # Estimated unknown concentration under the linear model
      unk.lin <- abs(-b0.l/b1.l)
       
      
      # Run quadratic regression
      x2 <- x*x
      
      quad <- lm(y ~ x + x2, weights = wt)
      
      quad.par <- summary(quad)
      
      b0.q <- quad.par$coefficients[1]
      b1.q <- quad.par$coefficients[2]
      b2.q <- quad.par$coefficients[3]
      
      # Estimated unknown concentration under the quadratic model
      unk.quad <- abs(((-b1.q)+sqrt((b1.q^2)-(4*b2.q*b0.q)))/(2*b2.q))
      
      
      # Compile results
      
      temp <- c(unk.conc[i], unk.lin, unk.quad, j, b0, b1, b2)

      res <- rbind(res, temp)
      
      }
    }
  }
}

## Data analysis of the simulation results
res <- as_tibble(res)

# Absolute and relative error under the linear & quadratic models
res$err.lin.abs <- res$unk.lin - res$unk.real
res$err.lin.rel <- (res$unk.lin - res$unk.real)/res$unk.real

res$err.quad.abs <- res$unk.quad - res$unk.real
res$err.quad.rel <- (res$unk.quad - res$unk.real)/res$unk.real

# Summary of errors
res.summ <- res %>% group_by(unk.real, rep) %>% summarise(avg.err.lin.abs = mean(err.lin.abs, na.rm = TRUE),
                                                          avg.err.lin.rel = mean(err.lin.rel, na.rm = TRUE),
                                                          avg.err.quad.abs = mean(err.quad.abs, na.rm = TRUE),
                                                          avg.err.quad.rel = mean(err.quad.rel, na.rm = TRUE))

temp1 <- res.summ %>% pivot_longer(cols = c("avg.err.lin.abs", "avg.err.quad.abs"),
                                      names_to = "order", values_to = "err.abs")
temp2 <- res.summ %>% pivot_longer(cols = c("avg.err.lin.rel", "avg.err.quad.rel"),
                                      names_to = "order.rel", values_to = "err.rel")
res.plot <- temp1 %>% select(unk.real, rep, order, err.abs)
res.plot$err.rel <- temp2$err.rel
res.plot$order <- res.plot$order %>% recode(avg.err.lin.abs = "Linear", avg.err.quad.abs = "Quadratic")
