# =============================================================================
# G. Temporal comparison (2018 vs 2023) of carrier frequency, per mutation x zone
#    Fisher's exact test (two-sided), Benjamini-Hochberg FDR across all m comparisons
# Requires: Results/DrugResistance_SingleMutations.xlsx (from A_single_mutations.R)
#           ghanaviaDrexel_long.xlsx (for pfdhfr I164L, which has no variant allele)
# Output  : Results/temporal_BH_correction.xlsx
# =============================================================================
suppressMessages({library(tidyverse); library(readxl); library(openxlsx)})

ZONES <- c("Coastal","Forest","Guinea savannah")
ORDER <- c("pfcrt K76T","pfcrt M74I","pfcrt N75E","pfmdr1 N86Y","pfmdr1 Y184F","pfmdr1 D1246Y",
           "pfdhfr N51I","pfdhfr C59R","pfdhfr S108N","pfdhfr I164L",
           "pfdhps S436A","pfdhps A437G","pfdhps I431V","pfdhps K540E","pfdhps A581G","pfdhps A613S")

cf <- read_excel("Results/DrugResistance_SingleMutations.xlsx", sheet="Carrier_Frequency", skip=1) %>%
  select(Year, Ecology, Gene, Mutation, N_total, N_Carrier)

# I164L: count samples with a call at codon 164 and any L allele (expected 0 carriers)
df <- read_excel("ghanaviaDrexel_long.xlsx")
df$Ecology <- ifelse(grepl("Sahel|Guinea", df$Ecology), "Guinea savannah", as.character(df$Ecology))
d164 <- df %>% filter(Amplicon=="dhfr-108-164") %>%
  mutate(aa = sub(".*--","",h_AATyped)) %>%
  mutate(a164 = str_match(aa, "164([A-Z])")[,2]) %>%
  filter(!is.na(a164)) %>%
  group_by(Year, Ecology, s_Sample) %>% summarise(L = any(a164=="L"), .groups="drop") %>%
  group_by(Year, Ecology) %>% summarise(N_total=n(), N_Carrier=sum(L), .groups="drop") %>%
  mutate(Gene="pfdhfr", Mutation="pfdhfr I164L")

tab <- bind_rows(cf, d164) %>% mutate(Year=as.integer(Year))
res <- tab %>% filter(Mutation %in% ORDER) %>%
  pivot_wider(names_from=Year, values_from=c(N_Carrier,N_total)) %>%
  rename(n18=N_Carrier_2018, N18=N_total_2018, n23=N_Carrier_2023, N23=N_total_2023) %>%
  rowwise() %>%
  mutate(`Raw p` = fisher.test(matrix(c(n18, N18-n18, n23, N23-n23), 2))$p.value) %>%
  ungroup() %>%
  mutate(Mutation = factor(Mutation, levels=ORDER), Ecology=factor(Ecology, levels=ZONES)) %>%
  arrange(Mutation, Ecology) %>%
  mutate(`BH-adj q` = p.adjust(`Raw p`, method="BH"),
         `Freq 2018 (%)`=round(100*n18/N18,1), `Freq 2023 (%)`=round(100*n23/N23,1),
         `Raw p`=round(`Raw p`,4), `BH-adj q`=round(`BH-adj q`,4))
message("m = ", nrow(res), " comparisons; q < 0.05: ", sum(res$`BH-adj q` < 0.05),
        "; raw p < 0.05: ", sum(res$`Raw p` < 0.05))
out <- res %>% transmute(Gene=sub(" .*","",Mutation), Mutation=sub(".* ","",Mutation),
                         `Ecological Zone`=Ecology, n_2018=n18, N_2018=N18, `Freq 2018 (%)`,
                         n_2023=n23, N_2023=N23, `Freq 2023 (%)`, `Raw p`, `BH-adj q`)
wb <- createWorkbook(); addWorksheet(wb,"Temporal Comparisons")
writeData(wb,1,"Temporal Changes in Drug Resistance Marker Carrier Frequency (2018 vs. 2023)",startRow=1)
writeData(wb,1,paste0("Fisher's exact test p-values adjusted for multiple comparisons (m = ",nrow(out),
                      ") using the Benjamini-Hochberg false-discovery-rate procedure."),startRow=2)
writeData(wb,1,out,startRow=4); saveWorkbook(wb,"Results/temporal_BH_correction.xlsx",overwrite=TRUE)
