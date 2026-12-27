# =============================================================================
# Wilson score 95% CI verification for carrier frequencies (no hard-coded counts)
# Recomputes Wilson intervals from N_Carrier / N_total in the analysis output and checks
# them against the CI columns written by A_single_mutations.R (tolerance 1e-3).
# Requires Results/DrugResistance_SingleMutations.xlsx (run A_single_mutations.R first).
# Base R only; matches binom::binom.confint(method="wilson").
# =============================================================================
suppressMessages({library(readxl); library(dplyr)})
wilson <- function(k, n, z = qnorm(0.975)) {
  p <- k/n; d <- 1 + z^2/n
  ctr <- (p + z^2/(2*n))/d; hw <- z*sqrt(p*(1-p)/n + z^2/(4*n^2))/d
  list(lower = pmax(0, ctr - hw), upper = pmin(1, ctr + hw))
}
cf <- read_excel("Results/DrugResistance_SingleMutations.xlsx", sheet="Carrier_Frequency", skip=1) %>%
  filter(N_total > 0)
w <- wilson(cf$N_Carrier, cf$N_total)
cf <- mutate(cf, lo = w$lower, hi = w$upper)
cat("Rows checked:", nrow(cf), "\n")
cat("Max |lower diff|:", max(abs(cf$lo - cf$CI_Lower)), " Max |upper diff|:", max(abs(cf$hi - cf$CI_Upper)), "\n")
stopifnot(max(abs(cf$lo - cf$CI_Lower)) < 1e-3, max(abs(cf$hi - cf$CI_Upper)) < 1e-3)

# Pooled (both years, all zones) carrier prevalence per mutation, with Wilson 95% CI
pooled <- cf %>% group_by(Gene, Mutation) %>%
  summarise(k = sum(N_Carrier), n = sum(N_total), .groups="drop") %>%
  mutate(`Freq (%)` = round(100*k/n,1),
         `CI lower (%)` = round(100*wilson(k,n)$lower,1), `CI upper (%)` = round(100*wilson(k,n)$upper,1))
print(as.data.frame(pooled), row.names = FALSE)
