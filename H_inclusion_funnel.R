# =============================================================================
# H. Sample inclusion funnel for haplotype analysis, by gene x zone x year
#   Enrolled          = unique analysed samples in that zone/year (n = 295 overall)
#   Absent            = no SeekDeep data for any required amplicon of the gene
#   Amplicon dropout  = >= 1 required amplicon missing/< MIN_READS (some data present)
#   Polyclonal        = all required amplicons pass, but COI > 1 at >= 1 of them
#   Analysis set      = all required amplicons pass and COI == 1 at every one
# Output: Results/TableS_inclusion_funnel.xlsx
# =============================================================================
suppressMessages({library(tidyverse); library(readxl); library(openxlsx)})
MIN_READS <- 100
df <- read_excel("ghanaviaDrexel_long.xlsx")
df$Ecology <- ifelse(grepl("Sahel|Guinea", df$Ecology), "Guinea savannah", as.character(df$Ecology))
ZONES <- c("Coastal","Forest","Guinea savannah")
enr <- df %>% distinct(s_Sample, Year, Ecology)
# A monoclonal call is unusable if any haplotype at that sample x amplicon is "Unmappable"
# (only dhps-436-437 has these; such samples cannot enter the pfdhps / pfdhfr-pfdhps analysis sets and are
#  counted as amplicon dropout unless already excluded as polyclonal)
unm <- df %>% group_by(s_Sample, Amplicon) %>% summarise(unmappable = any(h_AATyped=="Unmappable"), .groups="drop")
sa  <- df %>% distinct(s_Sample, Amplicon, .keep_all=TRUE) %>%
  left_join(unm, by=c("s_Sample","Amplicon")) %>%
  transmute(s_Sample, Amplicon, depth=s_ReadCntTotUsed, COI=s_COI, unmappable)

SETS <- list(
  "pfcrt (1 amplicon)"      = "pfcrt",
  "pfmdr1 (3 amplicons)"    = c("mdr1-86","mdr1-184","mdr1-1246"),
  "pfdhfr (2 amplicons)"    = c("dhfr-51-59","dhfr-108-164"),
  "pfdhps (4 amplicons)"    = c("dhps-436-437","dhps-540","dhps-581","dhps-613"),
  "K13 (5 amplicons)"       = c("k13-a","k13-b","k13-c","k13-f","k13-g"),
  "pfdhfr-pfdhps haplotype" = c("dhfr-51-59","dhfr-108-164","dhps-436-437","dhps-540","dhps-581","dhps-613"))

classify <- function(amps) {
  enr %>% rowwise() %>% mutate(
    d = list(sa %>% filter(s_Sample==s_Sample, Amplicon %in% amps))) %>% ungroup()
}
status <- function(amps) {
  s <- sa %>% filter(Amplicon %in% amps) %>% group_by(s_Sample) %>%
    summarise(n_present = sum(!is.na(depth)),
              n_pass = sum(!is.na(depth) & depth >= MIN_READS),
              max_coi = suppressWarnings(max(COI[!is.na(depth) & depth >= MIN_READS])),
              any_unm = any(unmappable & !is.na(depth) & depth >= MIN_READS),
              .groups="drop")
  enr %>% left_join(s, by="s_Sample") %>%
    mutate(n_present=replace_na(n_present,0L), n_pass=replace_na(n_pass,0L),
           Status = case_when(
             n_pass == length(amps) & max_coi == 1 & !any_unm ~ "set",
             n_pass == length(amps) & max_coi > 1 ~ "polyclonal",
             n_pass == length(amps) ~ "dropout",
             n_present == 0 ~ "absent",
             TRUE ~ "dropout"))
}
rows <- imap_dfr(SETS, function(amps, nm) {
  status(amps) %>% group_by(Ecology, Year) %>%
    summarise(Enrolled=n(), Set=sum(Status=="set"), Polyclonal=sum(Status=="polyclonal"),
              Dropout=sum(Status=="dropout"), Absent=sum(Status=="absent"), .groups="drop") %>%
    mutate(Gene=nm)
}) %>% mutate(Rate = round(100*Set/Enrolled,1))
wide <- rows %>% pivot_wider(id_cols=c(Gene,Ecology), names_from=Year,
          values_from=c(Enrolled,Set,Polyclonal,Dropout,Absent,Rate)) %>%
  rowwise() %>% mutate(`Fisher p` = fisher.test(matrix(c(Set_2018, Enrolled_2018-Set_2018,
                                                         Set_2023, Enrolled_2023-Set_2023),2))$p.value) %>% ungroup() %>%
  mutate(Gene=factor(Gene,levels=names(SETS)), Ecology=factor(Ecology,levels=ZONES)) %>% arrange(Gene,Ecology)
dir.create("Results", showWarnings=FALSE)
wb <- createWorkbook(); addWorksheet(wb,"Inclusion Funnel")
writeData(wb,1,"Table S2. Sample inclusion funnel - gene-level haplotype analysis set, by gene, zone and year",startRow=1)
writeData(wb,1,wide,startRow=3); saveWorkbook(wb,"Results/TableS_inclusion_funnel.xlsx",overwrite=TRUE)
