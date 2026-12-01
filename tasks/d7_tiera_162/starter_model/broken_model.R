# Deliberately Misspecified Starter Model for D7 Convergence & Diagnostic Repair
library(nlmixr2)
f <- function() {
  ini({
    tcl <- log(120.0)
    tv  <- log(800.0)
    tka <- log(0.05)
    eta.cl ~ 0.9
    eta.v  ~ 0.9
    prop.sd <- 0.5
  })
  model({
    cl <- exp(tcl + eta.cl)
    v  <- exp(tv + eta.v)
    ka <- exp(tka)
    d/dt(depot)  <- -ka * depot
    d/dt(center) <-  ka * depot - (cl / v) * center
    cp <- (center / v) * 1000
    cp ~ prop(prop.sd)
  })
}
