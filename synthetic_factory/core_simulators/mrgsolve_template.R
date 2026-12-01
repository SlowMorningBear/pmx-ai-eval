# Companion R/mrgsolve Template for pmx-ai-eval (executed inside docker/base-pmx.Dockerfile)
# Generates deterministic 1-compartment oral PopPK synthetic datasets with known ground truth.

suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})

code <- '
$PARAM TVCL = 5.0, TVV = 50.0, TVKA = 1.2, WT = 70, CRCL = 90, BETA_CRCL = 0.65
$CMT GUT CENT
$OMEGA 0.0625 0.04 0.09
$SIGMA 0.01 0.0025
$MAIN
double CL = TVCL * pow(WT/70.0, 0.75) * pow(CRCL/90.0, BETA_CRCL) * exp(ETA(1));
double V  = TVV  * pow(WT/70.0, 1.0)  * exp(ETA(2));
double KA = TVKA * exp(ETA(3));
$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT =  KA * GUT - (CL/V) * CENT;
$TABLE
double IPRED = (CENT / V) * 1000.0; // mg/L -> ng/mL
double DV = IPRED * (1.0 + EPS(1)) + EPS(2);
$CAPTURE IPRED DV CL V KA
'

generate_mrgsolve_study <- function(seed = 202601, n_subj = 60, dose = 100) {
  set.seed(seed)
  mod <- mcode("pmx_1cpt_oral", code)
  idata <- tibble(
    ID = seq_len(n_subj),
    WT = pmin(pmax(rnorm(n_subj, 72, 12), 45), 115),
    CRCL = pmin(pmax(rnorm(n_subj, 92, 22), 28), 145)
  )
  ev <- ev(amt = dose, cmt = 1)
  out <- mod %>%
    idata_set(idata) %>%
    ev(ev) %>%
    mrgsim(end = 48, delta = 1) %>%
    as_tibble()
  return(out)
}
