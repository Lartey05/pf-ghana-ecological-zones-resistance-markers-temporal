# =============================================================================
# F. Supplementary table: read depth per amplicon (s_ReadCntTotUsed)
# Samples with < MIN_READS reads at a locus are excluded from genotyping at that locus.
# Output: Results/supp_table_read_depth.xlsx
# =============================================================================
suppressMessages({library(tidyverse); library(readxl); library(openxlsx)})
MIN_READS <- 100
df <- read_excel("ghanaviaDrexel_long.xlsx")
per <- df %>% distinct(s_Sample, Amplicon, .keep_all=TRUE) %>%
  filter(!is.na(s_ReadCntTotUsed), s_ReadCntTotUsed >= MIN_READS)
labs <- tribble(~Gene,~Amplicon,~Label,
  "K13","k13-a","k13-a","K13","k13-b","k13-b","K13","k13-c","k13-c","K13","k13-f","k13-f","K13","k13-g","k13-g",
  "Pfcrt","pfcrt","pfcrt",
  "Pfmdr1","mdr1-86","mdr1 (codon 86)","Pfmdr1","mdr1-184","mdr1 (codon 184)","Pfmdr1","mdr1-1246","mdr1 (codon 1246)",
  "Pfdhfr","dhfr-51-59","dhfr (codons 51-59)","Pfdhfr","dhfr-108-164","dhfr (codons 108-164)",
  "Pfdhps","dhps-436-437","dhps (codons 436-437)","Pfdhps","dhps-540","dhps (codon 540)",
  "Pfdhps","dhps-581","dhps (codon 581)","Pfdhps","dhps-613","dhps (codon 613)")
out <- labs %>% left_join(per, by="Amplicon") %>% group_by(Gene=Gene.x, Amplicon, Label) %>%
  summarise(`N samples with data`=n(), `Median reads`=floor(median(s_ReadCntTotUsed)),
            Q1=floor(quantile(s_ReadCntTotUsed,.25,type=7)), Q3=floor(quantile(s_ReadCntTotUsed,.75,type=7)),
            Min=min(s_ReadCntTotUsed), Max=max(s_ReadCntTotUsed), .groups="drop") %>%
  arrange(match(Amplicon, labs$Amplicon))
dir.create("Results", showWarnings=FALSE)
wb <- createWorkbook(); addWorksheet(wb,"Read Depth by Locus")
writeData(wb,1,paste0("Supplementary Table S: Median Read Depth per Amplicon Locus (n = ",n_distinct(df$s_Sample)," Samples)"),startRow=1)
writeData(wb,1,paste0("Read depth = s_ReadCntTotUsed (total reads used after quality filtering per sample per amplicon). Samples with <",MIN_READS," reads at a locus were excluded from genotyping at that locus."),startRow=2)
writeData(wb,1,out %>% select(Gene,`Amplicon (target codons)`=Label,everything(),-Amplicon),startRow=3)
saveWorkbook(wb,"Results/supp_table_read_depth.xlsx",overwrite=TRUE)
