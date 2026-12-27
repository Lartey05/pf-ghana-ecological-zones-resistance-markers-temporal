# =============================================================================
# 07 Sample Characteristics — Number of Samples per Ecology per Year
# (Transmission strata collapsed)
# =============================================================================
required_packages <- c("tidyverse","openxlsx","readxl")
missing_packages  <- required_packages[
  !sapply(required_packages, requireNamespace, quietly=TRUE)]
if(length(missing_packages)>0) install.packages(missing_packages)
library(tidyverse); library(openxlsx); library(readxl)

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


sample_counts <- df %>%
  group_by(Year, Ecology) %>%
  summarise(N=n_distinct(s_Sample), .groups="drop") %>%
  arrange(Ecology, Year)

message("Sample counts per Year x Ecology:")
print(sample_counts, n=Inf)

wide_df <- sample_counts %>%
  pivot_wider(names_from=Year, values_from=N, names_prefix="Year_") %>%
  mutate(Total=Year_2018+Year_2023)

grand_total <- tibble(
  Ecology=factor("Grand Total"),
  Year_2018=sum(wide_df$Year_2018),
  Year_2023=sum(wide_df$Year_2023),
  Total=sum(wide_df$Total))

n_unique <- n_distinct(df$s_Sample)
message("Unique individual samples: ", n_unique)

# Excel output
BLUE_DARK<-createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE)
BLUE_HEADER<-createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
DATA_EVEN<-createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=10)
DATA_ODD <-createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=10)
TOTAL_ROW<-createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11)

wb <- createWorkbook()
addWorksheet(wb,"Sample_Characteristics")
headers <- c("Ecological Zone","2018","2023","Total")
mergeCells(wb,"Sample_Characteristics",cols=1:4,rows=1)
writeData(wb,"Sample_Characteristics",
  "Sample Characteristics — Number of Samples per Ecological Zone and Year (Transmission Collapsed)",
  startRow=1,startCol=1)
addStyle(wb,"Sample_Characteristics",BLUE_DARK,rows=1,cols=1:4,gridExpand=TRUE)
setRowHeights(wb,"Sample_Characteristics",rows=1,heights=24)
for(ci in seq_along(headers))
  writeData(wb,"Sample_Characteristics",headers[ci],startRow=2,startCol=ci)
addStyle(wb,"Sample_Characteristics",BLUE_HEADER,rows=2,cols=1:4,gridExpand=TRUE)
setRowHeights(wb,"Sample_Characteristics",rows=2,heights=28)

for(r in seq_len(nrow(wide_df))) {
  row_data <- wide_df[r,]
  excel_row <- r+2
  writeData(wb,"Sample_Characteristics",as.character(row_data$Ecology),
    startRow=excel_row,startCol=1)
  writeData(wb,"Sample_Characteristics",row_data$Year_2018,startRow=excel_row,startCol=2)
  writeData(wb,"Sample_Characteristics",row_data$Year_2023,startRow=excel_row,startCol=3)
  writeData(wb,"Sample_Characteristics",row_data$Total,startRow=excel_row,startCol=4)
  s <- if(r%%2==0) DATA_EVEN else DATA_ODD
  addStyle(wb,"Sample_Characteristics",s,rows=excel_row,cols=1:4,gridExpand=TRUE)
  setRowHeights(wb,"Sample_Characteristics",rows=excel_row,heights=22)
}
grand_row <- nrow(wide_df)+3
writeData(wb,"Sample_Characteristics","Grand Total",startRow=grand_row,startCol=1)
writeData(wb,"Sample_Characteristics",grand_total$Year_2018,startRow=grand_row,startCol=2)
writeData(wb,"Sample_Characteristics",grand_total$Year_2023,startRow=grand_row,startCol=3)
writeData(wb,"Sample_Characteristics",grand_total$Total,startRow=grand_row,startCol=4)
addStyle(wb,"Sample_Characteristics",TOTAL_ROW,rows=grand_row,cols=1:4,gridExpand=TRUE)
setRowHeights(wb,"Sample_Characteristics",rows=grand_row,heights=24)

note_row <- grand_row+2
writeData(wb,"Sample_Characteristics",
  paste0("Note: Grand total (",grand_total$Total,
         ") = person-timepoints. Unique individual samples: ",n_unique,
         ". Transmission strata collapsed."),
  startRow=note_row,startCol=1)
addStyle(wb,"Sample_Characteristics",
  createStyle(fontName="Arial",fontSize=9,textDecoration="italic",wrapText=TRUE),
  rows=note_row,cols=1)
mergeCells(wb,"Sample_Characteristics",cols=1:4,rows=note_row)
setRowHeights(wb,"Sample_Characteristics",rows=note_row,heights=28)
setColWidths(wb,"Sample_Characteristics",cols=1:4,widths=c(24,10,10,10))
freezePane(wb,"Sample_Characteristics",firstActiveRow=3)

if (!dir.exists("Results")) dir.create("Results")
saveWorkbook(wb,"Results/Sample_Characteristics.xlsx",overwrite=TRUE)
message("Saved: Sample_Characteristics.xlsx")
