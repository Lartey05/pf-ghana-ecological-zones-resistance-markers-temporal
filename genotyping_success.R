# =============================================================================
# Successfully Genotyped Samples per Ecological Zone and Year
# =============================================================================

for (pkg in c("tidyverse","openxlsx","readxl")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(readxl)

# ── Load data ──────────────────────────────────────────────────────────────────
df <- read_excel("ghanaviaDrexel_long.xlsx")
df$Ecology <- ifelse(grepl("Sahel|Guinea", df$Ecology), "Guinea savannah", as.character(df$Ecology))  # zone renamed: Sahel -> Guinea savannah
df$Ecology <- factor(df$Ecology, levels=c("Coastal","Forest","Guinea savannah"))
df$Year    <- as.integer(df$Year)

AMPLICONS <- c(
  "pfcrt",
  "mdr1-86","mdr1-184","mdr1-1246",
  "dhfr-51-59","dhfr-108-164",
  "dhps-436-437","dhps-540","dhps-581","dhps-613",
  "k13-a","k13-b","k13-c","k13-f","k13-g"
)

if (!dir.exists("Results")) dir.create("Results")

n_total_samples <- n_distinct(df$s_Sample)
n_expected      <- n_distinct(df$Amplicon)
message("Total unique samples: ", n_total_samples)
message("Amplicons in data:    ", n_expected)

# ── 1. Total enrolled per Zone x Year ─────────────────────────────────────────
total_samples <- df %>%
  distinct(s_Sample, Year, Ecology) %>%
  group_by(Year, Ecology) %>%
  summarise(N_enrolled = n(), .groups="drop")

# ── 2. Genotyped per Amplicon per Zone x Year ─────────────────────────────────
df_valid <- df %>%
  filter(!is.na(h_AATyped), h_AATyped != "Unmappable")

geno_per_amp <- df_valid %>%
  group_by(Year, Ecology, Amplicon) %>%
  summarise(N_genotyped = n_distinct(s_Sample), .groups="drop")

# ── 3. How many amplicons each sample was genotyped at ────────────────────────
amp_per_sample <- df_valid %>%
  group_by(s_Sample, Year, Ecology) %>%
  summarise(N_amplicons = n_distinct(Amplicon), .groups="drop")

# ── 4. Fully genotyped (all amplicons) ───────────────────────────────────────
fully_genotyped <- amp_per_sample %>%
  filter(N_amplicons == n_expected) %>%
  group_by(Year, Ecology) %>%
  summarise(N_fully_genotyped = n(), .groups="drop")

# ── 5. Wide summary table ─────────────────────────────────────────────────────
wide_amp <- geno_per_amp %>%
  pivot_wider(id_cols=c(Year,Ecology),
              names_from=Amplicon,
              values_from=N_genotyped,
              values_fill=0L) %>%
  select(Year, Ecology, any_of(AMPLICONS))

summary_tbl <- total_samples %>%
  left_join(fully_genotyped, by=c("Year","Ecology")) %>%
  left_join(wide_amp,        by=c("Year","Ecology")) %>%
  mutate(N_fully_genotyped   = replace_na(N_fully_genotyped, 0L),
         Pct_fully_genotyped = round(N_fully_genotyped/N_enrolled*100,1)) %>%
  arrange(Ecology, Year)

message("Summary table rows: ", nrow(summary_tbl))

# ── 6. Per-amplicon success rate ──────────────────────────────────────────────
amp_success <- geno_per_amp %>%
  left_join(total_samples, by=c("Year","Ecology")) %>%
  mutate(Success_pct = round(N_genotyped/N_enrolled*100,1)) %>%
  arrange(Ecology, Year, Amplicon)

# ── 7. Overall per amplicon (all zones combined) ──────────────────────────────
overall <- df_valid %>%
  group_by(Amplicon) %>%
  summarise(N_genotyped = n_distinct(s_Sample), .groups="drop") %>%
  mutate(N_total     = n_total_samples,
         Success_pct = round(N_genotyped/N_total*100,1)) %>%
  arrange(match(Amplicon, AMPLICONS))

# ── 8. Distribution of amplicons per sample ───────────────────────────────────
amp_dist <- amp_per_sample %>%
  group_by(Year, Ecology, N_amplicons) %>%
  summarise(N_samples=n(), .groups="drop") %>%
  mutate(across(c(Ecology), as.character)) %>%
  arrange(Ecology, Year, N_amplicons)

# ── 9. Excel output ───────────────────────────────────────────────────────────
message("Writing Excel...")

BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE,
  fgFill="#1F4E79",fontColour="white")
CH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,
  fgFill="#D6E4F0",wrapText=TRUE)
DE <- createStyle(halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=9,fgFill="#F7FBFF")
DO <- createStyle(halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=9)
PC <- createStyle(numFmt="0.0",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=9)

write_sheet <- function(wb, sn, dat, ttl, pct_cols=NULL) {
  addWorksheet(wb, sn)
  nc <- ncol(dat); nr <- nrow(dat)
  mergeCells(wb, sn, cols=1:nc, rows=1)
  writeData(wb, sn, ttl, startRow=1, startCol=1)
  addStyle(wb, sn, BH, rows=1, cols=1:nc, gridExpand=TRUE)
  setRowHeights(wb, sn, rows=1, heights=24)
  writeData(wb, sn, dat, startRow=2, startCol=1, colNames=TRUE)
  addStyle(wb, sn, CH, rows=2, cols=1:nc, gridExpand=TRUE)
  setRowHeights(wb, sn, rows=2, heights=30)
  for (r in seq_len(nr)) {
    addStyle(wb, sn, if(r%%2==0) DE else DO,
             rows=r+2, cols=1:nc, gridExpand=TRUE)
    if (!is.null(pct_cols))
      addStyle(wb, sn, PC, rows=r+2, cols=pct_cols, gridExpand=TRUE)
  }
  freezePane(wb, sn, firstActiveRow=3)
}

wb <- createWorkbook()

# Sheet 1: Summary by Zone x Year
s1 <- summary_tbl %>% mutate(across(c(Ecology), as.character))
write_sheet(wb, "Genotyping_Success_by_Zone", s1,
  paste0("Successfully Genotyped Samples per Ecological Zone and Year | ",
         "Total amplicons = ", n_expected),
  pct_cols=which(names(s1)=="Pct_fully_genotyped"))
setColWidths(wb,"Genotyping_Success_by_Zone",cols=1:ncol(s1),
  widths=c(7,10,11,18,18,rep(13,max(0,ncol(s1)-5))))

# Sheet 2: Per-amplicon success by Zone x Year
s2 <- amp_success %>% mutate(across(c(Ecology,Amplicon), as.character))
write_sheet(wb, "Per_Amplicon_by_Zone", s2,
  "Genotyping Success Rate per Amplicon per Ecological Zone and Year",
  pct_cols=which(names(s2)=="Success_pct"))
setColWidths(wb,"Per_Amplicon_by_Zone",
  cols=1:ncol(s2),widths=c(7,10,16,12,12,13))

# Sheet 3: Overall per amplicon
write_sheet(wb, "Overall_per_Amplicon", overall,
  paste0("Overall Genotyping Success per Amplicon | Total samples = ",
         n_total_samples),
  pct_cols=which(names(overall)=="Success_pct"))
setColWidths(wb,"Overall_per_Amplicon",
  cols=1:ncol(overall),widths=c(18,13,10,13))

# Sheet 4: Amplicons per sample distribution
write_sheet(wb, "Amplicons_per_Sample", amp_dist,
  "Number of Amplicons Successfully Genotyped per Sample")
setColWidths(wb,"Amplicons_per_Sample",
  cols=1:ncol(amp_dist),widths=c(7,10,16,12))

saveWorkbook(wb, "Results/Genotyping_Success.xlsx", overwrite=TRUE)
message("Saved: Results/Genotyping_Success.xlsx")
message()
message("=== SUMMARY ===")
print(summary_tbl %>%
  select(Year,Ecology,N_enrolled,N_fully_genotyped,Pct_fully_genotyped), n=Inf)
message()
message("=== OVERALL PER AMPLICON ===")
print(overall, n=Inf)
message("Done.")
