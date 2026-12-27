# =============================================================================
# Combine SeekDeep Amplicon Output Files Into One Long-Format Master File
# 
# INSTRUCTIONS:
#   1. Place all your SeekDeep output Excel files in one folder
#      (one file per amplicon, e.g. pfcrt.xlsx, mdr1-86.xlsx, etc.)
#   2. Set INPUT_FOLDER to that folder path
#   3. Run the script — it produces one combined long-format Excel file
#   4. Add Year, Ecology, Transmission columns afterwards
#
# The script:
#   - Reads every .xlsx file in the input folder
#   - Stacks them row-by-row (all columns must match)
#   - Writes a combined Excel file + a summary sheet
# =============================================================================

for (pkg in c("tidyverse","openxlsx","readxl")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(readxl)

# ── SETTINGS — edit these paths ───────────────────────────────────────────────
INPUT_FOLDER <- "C:/Users/Owner/Desktop/Resistance/Drug"  # folder containing your amplicon .xlsx files
OUTPUT_FILE  <- "C:/Users/Owner/Desktop/Resistance/Drug/combined_long.xlsx"  # output file

# ── Find all xlsx files ───────────────────────────────────────────────────────
if (!dir.exists(INPUT_FOLDER))
  stop("Folder not found: ", INPUT_FOLDER,
       "\nCreate the folder and place your SeekDeep output files inside it.")

files <- list.files(INPUT_FOLDER, pattern="\\.xlsx$",
                    full.names=TRUE, recursive=FALSE)

if (length(files)==0)
  stop("No .xlsx files found in: ", INPUT_FOLDER)

message("Found ", length(files), " file(s):")
for (f in files) message("  ", basename(f))
message()

# ── Read and combine ──────────────────────────────────────────────────────────
all_dfs <- list()
summary_rows <- list()

for (f in files) {
  fname <- tools::file_path_sans_ext(basename(f))
  message("Reading: ", basename(f))

  # Each SeekDeep file may have one or more sheets
  sheets <- getSheetNames(f)
  message("  Sheets: ", paste(sheets, collapse=", "))

  for (sn in sheets) {
    df <- tryCatch(
      read_excel(f, sheet=sn),
      error=function(e) {
        message("  ERROR reading sheet [",sn,"]: ", e$message)
        NULL
      })
    if (is.null(df) || nrow(df)==0) next

    # Add source tracking columns
    df <- df %>%
      mutate(source_file  = basename(f),
             source_sheet = sn)

    all_dfs[[length(all_dfs)+1]] <- df

    summary_rows[[length(summary_rows)+1]] <- data.frame(
      File       = basename(f),
      Sheet      = sn,
      N_rows     = nrow(df),
      N_samples  = n_distinct(df$s_Sample),
      Amplicons  = paste(unique(df$p_name), collapse="; "),
      stringsAsFactors=FALSE)

    message("  Read [", sn, "]: ", nrow(df), " rows, ",
            n_distinct(df$s_Sample), " samples, ",
            "amplicon(s): ", paste(unique(df$p_name), collapse=", "))
  }
}

if (length(all_dfs)==0)
  stop("No data read from any file. Check your files.")

# ── Bind all data ─────────────────────────────────────────────────────────────
message()
message("Combining all files...")

# Check column consistency
col_sets <- lapply(all_dfs, names)
all_cols <- Reduce(union, col_sets)
common_cols <- Reduce(intersect, col_sets)

if (length(all_cols) != length(common_cols)) {
  message("WARNING: not all files have identical columns.")
  message("  Columns in all files: ", length(common_cols))
  message("  Union of all columns: ", length(all_cols))
  message("  Missing in some files: ",
          paste(setdiff(all_cols, common_cols), collapse=", "))
  message("  Using bind_rows — missing columns will be NA")
}

combined <- bind_rows(all_dfs)

message("Combined: ", nrow(combined), " rows | ",
        n_distinct(combined$s_Sample), " unique samples | ",
        n_distinct(combined$p_name), " amplicons")
message("Amplicons: ", paste(sort(unique(combined$p_name)), collapse=", "))
message()

# ── Placeholder columns for Year, Ecology, Transmission ───────────────────────
# These will be added by the user later
# Add them now as empty columns so the structure matches the final format
if (!"Year"         %in% names(combined)) combined$Year         <- NA_integer_
if (!"Ecology"      %in% names(combined)) combined$Ecology      <- NA_character_
if (!"Transmission" %in% names(combined)) combined$Transmission <- NA_character_

# Reorder columns: metadata first, then SeekDeep columns
meta_cols <- c("s_Sample","Year","Ecology","Transmission","p_name")
seek_cols <- setdiff(names(combined),
                     c(meta_cols,"source_file","source_sheet"))
combined  <- combined %>%
  select(all_of(meta_cols),
         all_of(seek_cols),
         source_file, source_sheet)

# ── Sort ──────────────────────────────────────────────────────────────────────
combined <- combined %>%
  arrange(s_Sample, p_name)

# ── Write Excel ───────────────────────────────────────────────────────────────
message("Writing Excel output...")

BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE,
  fgFill="#1F4E79",fontColour="white")
CH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,
  fgFill="#D6E4F0",wrapText=TRUE)
DE <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9,fgFill="#F7FBFF")
DO <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)
NA_STY <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9,fontColour="#AAAAAA",textDecoration="italic")

wb <- createWorkbook()

# ── Sheet 1: Combined data ────────────────────────────────────────────────────
addWorksheet(wb,"Combined_Long_Format")
nc <- ncol(combined); nr <- nrow(combined)

title_txt <- paste0(
  "Combined SeekDeep Output — Long Format | ",
  n_distinct(combined$s_Sample), " samples | ",
  n_distinct(combined$p_name), " amplicons | ",
  nr, " rows\n",
  "NOTE: Add Year, Ecology, Transmission columns before running analysis scripts.")

mergeCells(wb,"Combined_Long_Format",cols=1:nc,rows=1)
writeData(wb,"Combined_Long_Format",title_txt,startRow=1,startCol=1)
addStyle(wb,"Combined_Long_Format",BH,rows=1,cols=1:nc,gridExpand=TRUE)
setRowHeights(wb,"Combined_Long_Format",rows=1,heights=45)

writeData(wb,"Combined_Long_Format",combined,startRow=2,startCol=1,colNames=TRUE)
addStyle(wb,"Combined_Long_Format",CH,rows=2,cols=1:nc,gridExpand=TRUE)
setRowHeights(wb,"Combined_Long_Format",rows=2,heights=28)

# Highlight empty Year/Ecology/Transmission columns in orange
empty_cols <- which(names(combined) %in% c("Year","Ecology","Transmission"))
EMPTY_STY  <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9,fgFill="#FFF2CC",fontColour="#7F6000",
  textDecoration="italic")
EMPTY_HDR  <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,
  fgFill="#FFD966",fontColour="#7F6000",wrapText=TRUE)
if (length(empty_cols)>0) {
  addStyle(wb,"Combined_Long_Format",EMPTY_HDR,
           rows=2,cols=empty_cols,gridExpand=TRUE)
}

for (r in seq_len(nr)) {
  s <- if(r%%2==0) DE else DO
  addStyle(wb,"Combined_Long_Format",s,rows=r+2,cols=1:nc,gridExpand=TRUE)
  if (length(empty_cols)>0)
    addStyle(wb,"Combined_Long_Format",EMPTY_STY,
             rows=r+2,cols=empty_cols,gridExpand=TRUE)
}
freezePane(wb,"Combined_Long_Format",firstActiveRow=3,firstActiveCol=6)
setColWidths(wb,"Combined_Long_Format",cols=1:nc,
  widths=c(14,8,12,14,14,rep(10,nc-5)))

# ── Sheet 2: Per-amplicon summary ─────────────────────────────────────────────
amp_summary <- combined %>%
  group_by(p_name) %>%
  summarise(N_rows=n(), N_samples=n_distinct(s_Sample),
            COI_1=sum(s_COI==1,na.rm=TRUE),
            COI_gt1=sum(s_COI>1,na.rm=TRUE),
            .groups="drop") %>%
  arrange(p_name)

addWorksheet(wb,"Amplicon_Summary")
mergeCells(wb,"Amplicon_Summary",cols=1:ncol(amp_summary),rows=1)
writeData(wb,"Amplicon_Summary",
  "Amplicon Summary — rows and samples per amplicon",
  startRow=1,startCol=1)
addStyle(wb,"Amplicon_Summary",BH,rows=1,
  cols=1:ncol(amp_summary),gridExpand=TRUE)
setRowHeights(wb,"Amplicon_Summary",rows=1,heights=22)
writeData(wb,"Amplicon_Summary",amp_summary,startRow=2,startCol=1,colNames=TRUE)
addStyle(wb,"Amplicon_Summary",CH,rows=2,
  cols=1:ncol(amp_summary),gridExpand=TRUE)
for (r in seq_len(nrow(amp_summary))) {
  addStyle(wb,"Amplicon_Summary",if(r%%2==0) DE else DO,
    rows=r+2,cols=1:ncol(amp_summary),gridExpand=TRUE)
}
setColWidths(wb,"Amplicon_Summary",cols=1:ncol(amp_summary),
  widths=c(18,10,12,10,12))

# ── Sheet 3: Source file summary ──────────────────────────────────────────────
src_df <- bind_rows(summary_rows)
addWorksheet(wb,"Source_Files")
mergeCells(wb,"Source_Files",cols=1:ncol(src_df),rows=1)
writeData(wb,"Source_Files","Source Files Summary",startRow=1,startCol=1)
addStyle(wb,"Source_Files",BH,rows=1,cols=1:ncol(src_df),gridExpand=TRUE)
setRowHeights(wb,"Source_Files",rows=1,heights=22)
writeData(wb,"Source_Files",src_df,startRow=2,startCol=1,colNames=TRUE)
addStyle(wb,"Source_Files",CH,rows=2,cols=1:ncol(src_df),gridExpand=TRUE)
for (r in seq_len(nrow(src_df))) {
  addStyle(wb,"Source_Files",if(r%%2==0) DE else DO,
    rows=r+2,cols=1:ncol(src_df),gridExpand=TRUE)
}
setColWidths(wb,"Source_Files",cols=1:ncol(src_df),
  widths=c(35,20,10,12,30))

# ── Sheet 4: Instructions ──────────────────────────────────────────────────────
addWorksheet(wb,"Instructions")
instructions <- c(
  "HOW TO USE THIS FILE",
  "",
  "Step 1 — Add Year, Ecology, Transmission",
  "  The yellow columns (Year, Ecology, Transmission) are currently empty.",
  "  Fill them in for each sample before running any analysis scripts.",
  "  You can use VLOOKUP or a merge in R/Python using your sample metadata file.",
  "",
  "Step 2 — Add metadata in R (recommended)",
  "  metadata <- read_excel('your_metadata_file.xlsx')",
  "  combined  <- read_excel('combined_long.xlsx', sheet='Combined_Long_Format')",
  "  final     <- combined %>% left_join(metadata, by='s_Sample')",
  "",
  "Step 3 — Apply quality filters before analysis",
  "  df <- df %>% filter(s_ReadCntTotUsed >= 100, c_ReadFrac >= 0.05)",
  "",
  "Step 4 — Run analysis scripts (A through E)",
  "  A_single_mutations.R",
  "  B_haplotypes.R",
  "  C_logistic_regression.R",
  "  D_k13_mutations.R",
  "  E_sample_characteristics.R",
  "",
  "AMPLICONS EXPECTED",
  "  pfcrt        — chloroquine resistance",
  "  mdr1-86      — pfmdr1 N86Y",
  "  mdr1-184     — pfmdr1 Y184F",
  "  mdr1-1246    — pfmdr1 D1246Y",
  "  dhfr-51-59   — pfdhfr N51I, C59R",
  "  dhfr-108-164 — pfdhfr S108N",
  "  dhps-436-437 — pfdhps I431V, S436A, A437G",
  "  dhps-540     — pfdhps K540E",
  "  dhps-581     — pfdhps A581G",
  "  dhps-613     — pfdhps A613S",
  "  k13-a        — kelch13 variants (positions 433-456)",
  "  k13-b        — kelch13 variants (positions 469-493)",
  "  k13-c        — kelch13 variants (positions 519-569)",
  "  k13-f        — kelch13 variants (positions 561-580)",
  "  k13-g        — kelch13 variants (positions 673-675)"
)
bold_rows <- c(1,3,8,13,16,22)
for (i in seq_along(instructions)) {
  writeData(wb,"Instructions",instructions[i],startRow=i,startCol=1)
  sty <- if(i %in% bold_rows)
    createStyle(textDecoration="bold",fontName="Arial",fontSize=10,wrapText=TRUE,
                fgFill=if(i==1)"#1F4E79" else "#D6E4F0",
                fontColour=if(i==1)"white" else "black")
  else
    createStyle(fontName="Arial",fontSize=10,wrapText=TRUE)
  addStyle(wb,"Instructions",sty,rows=i,cols=1)
}
setColWidths(wb,"Instructions",cols=1,widths=70)

saveWorkbook(wb, OUTPUT_FILE, overwrite=TRUE)
message("Saved: ", OUTPUT_FILE)
message()
message("Next step: add Year, Ecology, Transmission to the yellow columns,")
message("then run the analysis scripts A through E.")
