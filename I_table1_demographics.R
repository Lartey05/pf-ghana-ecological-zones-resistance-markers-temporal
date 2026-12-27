# =============================================================================
# I. Table 1: baseline characteristics, analysed (n = 295) vs non-analysed archived (n = 73)
# Inputs (NOT in the public repository - individual-level data, available on request):
#   Demographic_data.xlsx      two side-by-side blocks (2023 | 2018): Year, Region, ID, Sex, Age, Parasite Density
#   analysed_sample_IDs.xlsx   sheet 'Analysed Sample IDs' (section header rows + Sample ID, Year, Ecology)
# Tests: Mann-Whitney U (age, parasite density); Fisher's exact (sex, each zone vs rest);
#        chi-squared (survey year). Output: Results/Table1_demographic_comparison.xlsx
# =============================================================================
suppressMessages({library(tidyverse); library(readxl); library(openxlsx)})
raw <- read_excel("Demographic_data.xlsx", col_types="text")
blk <- function(i) raw[, i:(i+5)] %>% setNames(c("Year","Region","ID","Sex","Age","PD")) %>% filter(!is.na(ID))
dm  <- bind_rows(blk(1), blk(7)) %>%
  mutate(across(c(Year,Age,PD), as.numeric), ID=str_trim(ID), Region=str_trim(Region))
zone <- c("Greater Accra"="Coastal","Central"="Coastal","Western"="Coastal",
          "Ashanti"="Forest","Eastern"="Forest","Brong-Ahafo"="Forest","Bono"="Forest","Ahafo"="Forest","Bono East"="Forest",
          "Northern"="Guinea savannah","Upper East"="Guinea savannah","Upper West"="Guinea savannah")
dm$Zone <- zone[dm$Region]
stopifnot(!any(is.na(dm$Zone)), !any(duplicated(dm$ID)))
ids <- read_excel("analysed_sample_IDs.xlsx", sheet="Analysed Sample IDs") %>%
  filter(!is.na(Year)) %>% pull(`Sample ID`) %>% as.character()
dm$Group <- ifelse(dm$ID %in% ids, "Analysed", "Non-analysed")
stopifnot(sum(dm$Group=="Analysed")==length(ids))   # every analysed ID must have demographics
a <- filter(dm, Group=="Analysed"); b <- filter(dm, Group=="Non-analysed")
message("Analysed n = ",nrow(a),"; non-analysed n = ",nrow(b))

iqr <- function(x, f=function(v) format(round(v), big.mark=",")) {
  q <- quantile(x, c(.25,.5,.75), na.rm=TRUE, type=7); sprintf("%s (%s\u2013%s)", f(q[2]), f(q[1]), f(q[3])) }
pct <- function(k,n) sprintf("%d (%.1f%%)", k, 100*k/n)
pf  <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
fz  <- function(z) fisher.test(table(factor(dm$Zone==z, c(TRUE,FALSE)), dm$Group))$p.value
tab <- tribble(~Characteristic, ~Analysed, ~NonAnalysed, ~p,
  "Age, median (IQR)", iqr(a$Age), iqr(b$Age), pf(wilcox.test(a$Age, b$Age, exact=FALSE)$p.value),
  "Male sex, n (%)", pct(sum(a$Sex=="M"),nrow(a)), pct(sum(b$Sex=="M"),nrow(b)),
      pf(fisher.test(table(dm$Sex=="M", dm$Group))$p.value),
  "Parasite density, median (IQR)", iqr(a$PD), iqr(b$PD), pf(wilcox.test(a$PD, b$PD, exact=FALSE)$p.value),
  "Ecological zone, n (%)", "", "", "",
  "   Coastal savannah", pct(sum(a$Zone=="Coastal"),nrow(a)), pct(sum(b$Zone=="Coastal"),nrow(b)), pf(fz("Coastal")),
  "   Forest", pct(sum(a$Zone=="Forest"),nrow(a)), pct(sum(b$Zone=="Forest"),nrow(b)), pf(fz("Forest")),
  "   Guinea savannah", pct(sum(a$Zone=="Guinea savannah"),nrow(a)), pct(sum(b$Zone=="Guinea savannah"),nrow(b)), pf(fz("Guinea savannah")),
  "Survey year, n (%)", "", "", "",
  "   2018", pct(sum(a$Year==2018),nrow(a)), pct(sum(b$Year==2018),nrow(b)),
      pf(chisq.test(table(dm$Year, dm$Group), correct=FALSE)$p.value),
  "   2023", pct(sum(a$Year==2023),nrow(a)), pct(sum(b$Year==2023),nrow(b)), "")
names(tab) <- c("Characteristic", sprintf("Analysed, n = %d",nrow(a)), sprintf("Non-analysed archived, n = %d",nrow(b)), "p-value")
dir.create("Results", showWarnings=FALSE)
wb <- createWorkbook(); addWorksheet(wb,"Table 1")
writeData(wb,1,"Table 1. Baseline Characteristics of Analysed and Non-analysed Archived Samples",startRow=1)
writeData(wb,1,tab,startRow=3); saveWorkbook(wb,"Results/Table1_demographic_comparison.xlsx",overwrite=TRUE)
print(as.data.frame(tab))
