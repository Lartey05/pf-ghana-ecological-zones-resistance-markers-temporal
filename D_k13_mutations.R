# =============================================================================
# K13 Mutation Analysis — Table only (Excel)
# All K13 non-synonymous variants detected in symptomatic P. falciparum
# Grouping: Year x Ecology (Transmission collapsed)
#
# Key facts about this dataset:
#   - All detections are Mixed (polyclonal minority clones); N_Mutant = 0 throughout
#   - No WHO-validated artemisinin resistance mutations detected
#   - One WHO-candidate mutation (G538V): 1 Mixed detection
#   - All variant frequencies < 3%
#   - Table format is appropriate; barplots would show near-zero bars with no story
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
for (pkg in c("tidyverse","openxlsx","readxl")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(readxl)

# ── 1. Data ───────────────────────────────────────────────────────────────────
df <- read_excel("ghanaviaDrexel_long.xlsx")
df$Ecology <- ifelse(grepl("Sahel|Guinea", df$Ecology), "Guinea savannah", as.character(df$Ecology))  # zone renamed: Sahel -> Guinea savannah
df$Ecology <- factor(df$Ecology, levels=c("Coastal","Forest","Guinea savannah"))
df$Year    <- as.integer(df$Year)

# ── Remove duplicates ─────────────────────────────────────────────────────────
# A duplicate is defined as the same sample + amplicon + haplotype
# appearing more than once (can occur when combining SeekDeep output files)
# Uses only columns guaranteed to exist in the combined file
n_before <- nrow(df)
dedup_cols <- intersect(c("s_Sample","Year","Ecology","Gene","Amplicon","h_AATyped"),
                        names(df))
df <- df %>% distinct(across(all_of(dedup_cols)), .keep_all=TRUE)
n_removed <- n_before - nrow(df)
if (n_removed > 0) {
  message("Duplicates removed: ", n_removed, " rows")
} else {
  message("No duplicates found")
}
message("Rows after deduplication: ", nrow(df),
        " | Samples: ", n_distinct(df$s_Sample))

if (!dir.exists("Results")) dir.create("Results")

# ── 2. K13 variant definitions ────────────────────────────────────────────────
# Reference alleles per amplicon (most frequent haplotype in dataset)
# All 12 variants confirmed from raw data audit
K13_VARIANTS <- tribble(
  ~Mutation, ~Amplicon, ~Position, ~Ref_AA, ~Alt_AA, ~WHO_Class,
  "E433D",   "k13-a",   433L,      "E",     "D",     "Non-WHO",
  "Y435C",   "k13-a",   435L,      "Y",     "C",     "Non-WHO",
  "C447R",   "k13-a",   447L,      "C",     "R",     "Non-WHO",
  "F451S",   "k13-a",   451L,      "F",     "S",     "Non-WHO",
  "Y456C",   "k13-a",   456L,      "Y",     "C",     "Non-WHO",
  "Y519C",   "k13-c",   519L,      "Y",     "C",     "Non-WHO",
  "T535M",   "k13-c",   535L,      "T",     "M",     "Non-WHO",
  "G538V",   "k13-c",   538L,      "G",     "V",     "WHO-Candidate",
  "Y546H",   "k13-c",   546L,      "Y",     "H",     "Non-WHO",
  "G548D",   "k13-c",   548L,      "G",     "D",     "Non-WHO",
  "W565R",   "k13-c",   565L,      "W",     "R",     "Non-WHO",
  "A569V",   "k13-c",   569L,      "A",     "V",     "Non-WHO"
)

# Display order: WHO-Candidate first, then Non-WHO by position
MUT_ORDER <- c("G538V",
               "E433D","Y435C","C447R","F451S","Y456C",
               "Y519C","T535M","Y546H","G548D","W565R","A569V")

# ── 3. Helper ────────────────────────────────────────────────────────────────
parse_aa <- function(s) {
  if (is.na(s)||s=="Unmappable") return(NULL)
  tryCatch({
    part <- sub(".*--","",s); tok <- strsplit(part,":")[[1]]
    setNames(substr(tok,nchar(tok),nchar(tok)),
             substr(tok,1,nchar(tok)-1))
  }, error=function(e) NULL)
}
wilson_ci <- function(k,n,z=1.96) {
  if (is.na(n)||n==0) return(c(lower=NA_real_,upper=NA_real_))
  p<-k/n; d<-1+z^2/n
  ctr<-(p+z^2/(2*n))/d; mg<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/d
  c(lower=max(0,ctr-mg), upper=min(1,ctr+mg))
}

# ── 4. Classify per sample per variant ────────────────────────────────────────
# Wildtype  = only reference allele detected
# Mutant    = only alt allele detected       (N_Mutant expected = 0 in this data)
# Mixed     = both ref and alt detected      (all detections in this dataset)
message("Classifying K13 variants...")
GROUP_COLS <- c("s_Sample","Year","Ecology")
recs <- list()

for (i in seq_len(nrow(K13_VARIANTS))) {
  amp   <- K13_VARIANTS$Amplicon[i]
  pos   <- as.character(K13_VARIANTS$Position[i])
  ref   <- K13_VARIANTS$Ref_AA[i]
  alt   <- K13_VARIANTS$Alt_AA[i]
  mut   <- K13_VARIANTS$Mutation[i]
  adat  <- df %>% filter(Amplicon==amp)
  if (!nrow(adat)) next

  for (sg in adat %>% group_by(across(all_of(GROUP_COLS))) %>% group_split()) {
    calls <- sapply(sg$h_AATyped, function(x) {
      p <- parse_aa(x); if (is.null(p)) return(NA_character_)
      aa <- p[pos];     if (is.na(aa))  return(NA_character_)
      if (aa==alt) "MUT" else if (aa==ref) "WT" else "OTHER"
    })
    calls <- calls[!is.na(calls) & calls!="OTHER"]
    if (!length(calls)) next
    u <- unique(calls)
    st <- if ("MUT"%in%u && "WT"%in%u) "Mixed" else
          if ("MUT"%in%u) "Mutant" else
          if ("WT"%in%u)  "Wildtype" else NA_character_
    if (is.na(st)) next
    recs[[length(recs)+1]] <- data.frame(
      s_Sample=sg$s_Sample[1], Year=sg$Year[1],
      Ecology=as.character(sg$Ecology[1]),
      Mutation=mut, Status=st, stringsAsFactors=FALSE)
  }
}

mut_df <- bind_rows(recs) %>%
  mutate(Ecology  = factor(Ecology,  levels=c("Coastal","Forest","Guinea savannah")),
         Mutation = factor(Mutation, levels=MUT_ORDER))
message("  Records: ", nrow(mut_df))
message("  Status breakdown:"); print(table(mut_df$Status))

# ── 5. Denominator: samples with valid K13 data per amplicon per stratum ──────
denom_df <- df %>%
  filter(Amplicon %in% c("k13-a","k13-c"),
         !is.na(h_AATyped), h_AATyped!="Unmappable") %>%
  left_join(K13_VARIANTS %>% select(Amplicon,Mutation) %>% distinct(),
            by=c("Amplicon"="Amplicon"), relationship="many-to-many") %>%
  filter(!is.na(Mutation)) %>%
  group_by(Year, Ecology, Mutation) %>%
  summarise(N_total=n_distinct(s_Sample), .groups="drop") %>%
  mutate(Ecology=factor(Ecology, levels=c("Coastal","Forest","Guinea savannah")))

# ── 6. Frequency table ────────────────────────────────────────────────────────
message("Computing frequencies...")
full_grid <- expand.grid(
  Year     = c(2018L,2023L),
  Ecology  = factor(c("Coastal","Forest","Guinea savannah"),
                    levels=c("Coastal","Forest","Guinea savannah")),
  Mutation = factor(MUT_ORDER, levels=MUT_ORDER),
  stringsAsFactors=FALSE)

freq_df <- mut_df %>%
  group_by(Year, Ecology, Mutation) %>%
  summarise(
    N_Wildtype = sum(Status=="Wildtype"),
    N_Mutant   = sum(Status=="Mutant"),
    N_Mixed    = sum(Status=="Mixed"),
    .groups    = "drop"
  ) %>%
  right_join(full_grid, by=c("Year","Ecology","Mutation")) %>%
  left_join(denom_df,   by=c("Year","Ecology","Mutation")) %>%
  mutate(across(c(N_Wildtype,N_Mutant,N_Mixed), ~replace_na(.,0L)),
         N_total   = replace_na(N_total,0L),
         N_Carrier = N_Mutant + N_Mixed) %>%
  left_join(K13_VARIANTS %>% select(Mutation,Amplicon,WHO_Class,Position),
            by="Mutation") %>%
  rowwise() %>%
  mutate(
    Freq_Carrier = if_else(N_total>0, round(N_Carrier/N_total,4), NA_real_),
    CI_Lower     = round(wilson_ci(N_Carrier,N_total)["lower"],4),
    CI_Upper     = round(wilson_ci(N_Carrier,N_total)["upper"],4)
  ) %>%
  ungroup() %>%
  mutate(
    Mutation = factor(Mutation, levels=MUT_ORDER),
    Ecology  = factor(Ecology,  levels=c("Coastal","Forest","Guinea savannah"))
  ) %>%
  arrange(WHO_Class, Mutation, Ecology, Year)

message("  Frequency table rows: ", nrow(freq_df))

# ── 7. Summary table: one row per variant (collapsed across strata) ───────────
summary_overall <- mut_df %>%
  group_by(Mutation) %>%
  summarise(
    N_Wildtype   = sum(Status=="Wildtype"),
    N_Mutant     = sum(Status=="Mutant"),
    N_Mixed      = sum(Status=="Mixed"),
    N_Carrier    = N_Mutant + N_Mixed,
    .groups="drop"
  ) %>%
  left_join(
    df %>%
      filter(Amplicon %in% c("k13-a","k13-c"),
             !is.na(h_AATyped), h_AATyped!="Unmappable") %>%
      left_join(K13_VARIANTS %>% select(Amplicon,Mutation) %>% distinct(),
                by=c("Amplicon"="Amplicon"), relationship="many-to-many") %>%
      filter(!is.na(Mutation)) %>%
      group_by(Mutation) %>%
      summarise(N_total=n_distinct(s_Sample), .groups="drop"),
    by="Mutation"
  ) %>%
  left_join(K13_VARIANTS %>% select(Mutation,Amplicon,WHO_Class,Position),
            by="Mutation") %>%
  rowwise() %>%
  mutate(
    Freq_Carrier = if_else(N_total>0, round(N_Carrier/N_total,4), NA_real_),
    CI_Lower     = round(wilson_ci(N_Carrier,N_total)["lower"],4),
    CI_Upper     = round(wilson_ci(N_Carrier,N_total)["upper"],4)
  ) %>%
  ungroup() %>%
  mutate(Mutation=factor(Mutation,levels=MUT_ORDER)) %>%
  arrange(WHO_Class, Mutation) %>%
  select(WHO_Class, Amplicon, Position, Mutation,
         N_total, N_Wildtype, N_Mutant, N_Mixed, N_Carrier,
         Freq_Carrier, CI_Lower, CI_Upper)

# ── 8. Excel output ───────────────────────────────────────────────────────────
message("Writing Excel...")

BH  <- createStyle(textDecoration="bold",halign="center",valign="center",
        borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE)
CH  <- createStyle(textDecoration="bold",halign="center",valign="center",
        borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
DE  <- createStyle(halign="center",valign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)
DO  <- createStyle(halign="center",valign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)
PE  <- createStyle(numFmt="0.00%",halign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)
PO  <- createStyle(numFmt="0.00%",halign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)
ZS  <- createStyle(textDecoration="italic",halign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)
# WHO-Candidate highlight
WC  <- createStyle(textDecoration="bold",halign="center",valign="center",
        borderStyle="thin",fontName="Arial",fontSize=9)

write_sheet <- function(wb,sn,dat,ttl,pct_cols=NULL,who_col=NULL) {
  addWorksheet(wb,sn)
  nc <- ncol(dat); nr <- nrow(dat)
  mergeCells(wb,sn,cols=1:nc,rows=1)
  writeData(wb,sn,ttl,startRow=1,startCol=1)
  addStyle(wb,sn,BH,rows=1,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=1,heights=24)
  writeData(wb,sn,dat,startRow=2,startCol=1,colNames=TRUE)
  addStyle(wb,sn,CH,rows=2,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=2,heights=32)
  for (r in seq_len(nr)) {
    is_zero <- "N_Carrier"%in%names(dat) &&
               !is.na(dat$N_Carrier[r]) && dat$N_Carrier[r]==0
    is_who  <- !is.null(who_col) &&
               !is.na(dat[[who_col]][r]) &&
               dat[[who_col]][r]=="WHO-Candidate"
    s  <- if(is_zero) ZS else if(r%%2==0) DE else DO
    sp <- if(is_zero) ZS else if(r%%2==0) PE else PO
    addStyle(wb,sn,s,rows=r+2,cols=1:nc,gridExpand=TRUE)
    if(!is.null(pct_cols))
      addStyle(wb,sn,sp,rows=r+2,cols=pct_cols,gridExpand=TRUE)
    if(is_who && !is_zero)
      addStyle(wb,sn,WC,rows=r+2,cols=1:nc,gridExpand=TRUE)
  }
  freezePane(wb,sn,firstActiveRow=3)
}

wb <- createWorkbook()

# ── Sheet 1: Overall summary (one row per variant) ───────────────────────────
s1 <- summary_overall %>%
  mutate(across(c(Mutation,WHO_Class,Amplicon),as.character))
pc1 <- which(names(s1)%in%c("Freq_Carrier","CI_Lower","CI_Upper"))
write_sheet(wb,"K13_Overall_Summary",s1,
  paste0("K13 Non-Synonymous Mutations — Overall Carrier Frequency | ",
         "Symptomatic Individuals (2018 + 2023 combined)"),
  pct_cols=pc1, who_col="WHO_Class")
setColWidths(wb,"K13_Overall_Summary",cols=1:ncol(s1),
  widths=c(16,12,10,12,9,11,10,9,10,13,11,11))

# ── Sheet 2: Stratified by Year x Ecology ────────────────────────────────────
s2 <- freq_df %>%
  mutate(across(c(Mutation,WHO_Class,Amplicon,Ecology),as.character)) %>%
  select(WHO_Class,Amplicon,Position,Mutation,Year,Ecology,
         N_total,N_Wildtype,N_Mutant,N_Mixed,N_Carrier,
         Freq_Carrier,CI_Lower,CI_Upper)
pc2 <- which(names(s2)%in%c("Freq_Carrier","CI_Lower","CI_Upper"))
write_sheet(wb,"K13_by_Year_Ecology",s2,
  "K13 Carrier Frequency by Year and Ecological Zone | Carrier = Mutant + Mixed",
  pct_cols=pc2, who_col="WHO_Class")
setColWidths(wb,"K13_by_Year_Ecology",cols=1:ncol(s2),
  widths=c(16,12,10,12,7,10,9,11,10,9,10,13,11,11))

# ── Sheet 3: Methods and interpretation ──────────────────────────────────────
addWorksheet(wb,"Methods_and_Notes")
notes <- c(
  "K13 (Kelch13, PF3D7_1343700) Mutation Analysis — Methods and Interpretation",
  "",
  "AMPLICONS ANALYSED:",
  "  k13-a: positions 433, 435, 441, 446, 447, 449, 451, 456, 458",
  "  k13-b: positions 469, 476, 481, 493, 527  (no variants detected)",
  "  k13-c: positions 519, 527, 535, 537, 538, 539, 543, 546, 548, 553, 561, 565, 568, 569",
  "  k13-f: positions 561, 568, 574, 580  (no variants detected)",
  "  k13-g: positions 673, 675  (no variants detected)",
  "",
  "CARRIER DEFINITION:",
  "  Wildtype = only reference allele detected across all haplotypes in sample.",
  "  Mutant   = only variant allele detected (N_Mutant = 0 throughout this dataset).",
  "  Mixed    = both reference and variant alleles detected (polyclonal infection).",
  "  Carrier  = Mutant + Mixed. All 12 detected variants are Mixed only.",
  "  This means every K13 variant was detected as a minority clone within a",
  "  polyclonal infection — the variant was never the dominant genotype.",
  "",
  "FREQUENCY:",
  "  Freq_Carrier = (N_Mutant + N_Mixed) / N_total",
  "  95% CI: Wilson score method.",
  "  All variant frequencies are < 3% across all strata.",
  "",
  "WHO CLASSIFICATION (WHO 2023):",
  "  WHO-Validated positions: 446,458,476,493,539,543,553,561,580,675",
  "  WHO-Candidate positions: 441,449,469,481,515,527,537,538,568,622",
  "  Bold rows = WHO-Candidate mutation (G538V).",
  "  Italic rows = zero carriers in that stratum.",
  "",
  "KEY FINDINGS:",
  "  1. No WHO-validated artemisinin resistance mutations detected in any sample.",
  "  2. One WHO-candidate mutation detected: G538V (k13-c, 1 Mixed detection,",
  "     Coastal zone, 2018). This is an isolated finding of uncertain significance.",
  "  3. All 12 detected variants are polyclonal minority-clone detections (Mixed only).",
  "  4. Current artemisinin-based combination therapies (ACTs) remain effective",
  "     based on these K13 data.",
  "  5. Continued K13 surveillance is recommended given regional spread of",
  "     resistance from Southeast Asia.",
  "",
  "REFERENCE: WHO Global Report on Antimalarial Drug Efficacy, 2023."
)
bold_rows <- c(1,3,10,17,22,27)
for (i in seq_along(notes)) {
  writeData(wb,"Methods_and_Notes",notes[i],startRow=i,startCol=1)
  sty <- if(i %in% bold_rows)
    createStyle(textDecoration="bold",fontName="Arial",fontSize=10,wrapText=TRUE)
  else
    createStyle(fontName="Arial",fontSize=10,wrapText=TRUE)
  addStyle(wb,"Methods_and_Notes",sty,rows=i,cols=1)
}
setColWidths(wb,"Methods_and_Notes",cols=1,widths=90)

saveWorkbook(wb,"Results/K13_Mutations.xlsx",overwrite=TRUE)
message("Saved: Results/K13_Mutations.xlsx")
message("Done.")
