# =============================================================================
# Logistic Regression — Year Effect on Drug Resistance Carrier Status
# Model: Carrier ~ Year  (Firth penalised, per Ecology zone)
# Transmission collapsed. Reference: Year=2018.
# pfcrt excluded from regression (near-complete separation) — descriptive table only.
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
for (pkg in c("tidyverse","openxlsx","scales","readxl","logistf")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(scales)
library(readxl);    library(logistf)

# ── 1. Data ───────────────────────────────────────────────────────────────────
df <- read_excel("ghanaviaDrexel_long.xlsx")
df$Ecology <- ifelse(grepl("Sahel|Guinea", df$Ecology), "Guinea savannah", as.character(df$Ecology))  # zone renamed: Sahel -> Guinea savannah
df$Ecology <- factor(df$Ecology,levels=c("Coastal","Forest","Guinea savannah"))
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

if (!dir.exists("Results"))                      dir.create("Results")
if (!dir.exists("Results/Logistic_Regression")) dir.create("Results/Logistic_Regression")

# ── 2. Mutation maps (all directions verified) ────────────────────────────────
MUTATION_MAP <- list(
  "pfcrt" = list(
    `76`=c(K="WT",T="MUT"),  # K76T: K=wildtype, T=mutant
    `74`=c(M="WT",I="MUT"),  # M74I
    `75`=c(N="WT",E="MUT")), # N75E
  "mdr1-86"      = list(`86`  =c(N="WT",Y="MUT")),
  "mdr1-184"     = list(`184` =c(Y="WT",F="MUT")),
  "mdr1-1246"    = list(`1246`=c(D="WT",Y="MUT")),
  "dhfr-51-59"   = list(`51`=c(N="WT",I="MUT"),`59`=c(C="WT",R="MUT")),
  "dhfr-108-164" = list(`108` =c(S="WT",N="MUT")),
  "dhps-436-437" = list(
    `431`=c(I="WT",V="MUT"),
    `436`=c(S="WT",A="MUT"),  # S436A: S=3D7 wildtype, A=mutant; rare F/Y alleles (3 samples) excluded from this call
    `437`=c(A="WT",G="MUT")),
  "dhps-540" = list(`540`=c(K="WT",E="MUT")),
  "dhps-581" = list(`581`=c(A="WT",G="MUT")),
  "dhps-613" = list(`613`=c(A="WT",S="MUT"))
)
MUT_LABELS <- c(
  "pfcrt_76"="pfcrt K76T",         "pfcrt_74"="pfcrt M74I",
  "pfcrt_75"="pfcrt N75E",         "mdr1-86_86"="pfmdr1 N86Y",
  "mdr1-184_184"="pfmdr1 Y184F",   "mdr1-1246_1246"="pfmdr1 D1246Y",
  "dhfr-51-59_51"="pfdhfr N51I",   "dhfr-51-59_59"="pfdhfr C59R",
  "dhfr-108-164_108"="pfdhfr S108N",
  "dhps-436-437_431"="pfdhps I431V","dhps-436-437_436"="pfdhps S436A",
  "dhps-436-437_437"="pfdhps A437G","dhps-540_540"="pfdhps K540E",
  "dhps-581_581"="pfdhps A581G",    "dhps-613_613"="pfdhps A613S")
MUT_ORDER <- c(
  "pfcrt K76T","pfcrt M74I","pfcrt N75E",
  "pfmdr1 N86Y","pfmdr1 Y184F","pfmdr1 D1246Y",
  "pfdhfr N51I","pfdhfr C59R","pfdhfr S108N",
  "pfdhps I431V","pfdhps S436A","pfdhps A437G",
  "pfdhps K540E","pfdhps A581G","pfdhps A613S")
GENE_MAP <- c(
  "pfcrt K76T"="pfcrt",    "pfcrt M74I"="pfcrt",    "pfcrt N75E"="pfcrt",
  "pfmdr1 N86Y"="pfmdr1",  "pfmdr1 Y184F"="pfmdr1", "pfmdr1 D1246Y"="pfmdr1",
  "pfdhfr N51I"="pfdhfr",  "pfdhfr C59R"="pfdhfr",  "pfdhfr S108N"="pfdhfr",
  "pfdhps I431V"="pfdhps", "pfdhps S436A"="pfdhps",  "pfdhps A437G"="pfdhps",
  "pfdhps K540E"="pfdhps", "pfdhps A581G"="pfdhps",  "pfdhps A613S"="pfdhps")
PFCRT_EXCL <- c("pfcrt K76T","pfcrt M74I","pfcrt N75E")

# ── 3. Helper ────────────────────────────────────────────────────────────────
parse_aa <- function(s) {
  if (is.na(s)||s=="Unmappable") return(NULL)
  tryCatch({
    part <- sub(".*--","",s); tok <- strsplit(part,":")[[1]]
    setNames(substr(tok,nchar(tok),nchar(tok)),
             substr(tok,1,nchar(tok)-1))
  }, error=function(e) NULL)
}

# ── 4. Classify mutations — Carrier = Mutant + Mixed ─────────────────────────
message("Classifying mutations...")
GRP <- c("s_Sample","Year","Ecology")
recs <- list()
for (amp in names(MUTATION_MAP)) {
  adat <- df %>% filter(Amplicon==amp); if (!nrow(adat)) next
  for (pos in names(MUTATION_MAP[[amp]])) {
    amap <- MUTATION_MAP[[amp]][[pos]]
    lbl  <- MUT_LABELS[paste(amp,pos,sep="_")]
    for (sg in adat %>% group_by(across(all_of(GRP))) %>% group_split()) {
      v <- sapply(sg$h_AATyped,function(x){
        p<-parse_aa(x); if(is.null(p)) return(NA_character_)
        aa<-p[pos]; if(is.na(aa)) return(NA_character_)
        r<-amap[aa]; if(is.na(r)) "OTHER" else r
      })
      v <- v[!is.na(v)&v!="OTHER"]; if(!length(v)) next
      u <- unique(v)
      st <- if("MUT"%in%u&&"WT"%in%u) "Mixed" else
            if("MUT"%in%u) "Mutant" else
            if("WT"%in%u)  "Wildtype" else NA_character_
      if(is.na(st)) next
      # Carrier = 1 if Mutant OR Mixed (resistant allele detected)
      recs[[length(recs)+1]] <- data.frame(
        s_Sample=sg$s_Sample[1],Year=sg$Year[1],
        Ecology=as.character(sg$Ecology[1]),
        Mutation=lbl,Status=st,
        Carrier=as.integer(st%in%c("Mutant","Mixed")),
        stringsAsFactors=FALSE)
    }
  }
}
mut_df <- bind_rows(recs) %>%
  mutate(Year    =factor(Year,    levels=c("2018","2023")),
         Ecology =factor(Ecology, levels=c("Coastal","Forest","Guinea savannah")),
         Mutation=factor(Mutation,levels=MUT_ORDER),
         Gene    =factor(GENE_MAP[as.character(Mutation)],
                         levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")))
message("  Records: ",nrow(mut_df))

# ── 5. Fit Firth logistic regression ─────────────────────────────────────────
# Model: Carrier ~ Year per Mutation x Ecology
# pfcrt excluded (near-complete separation) — descriptive table built instead
message("Fitting Firth models...")
reg_results <- list()
desc_results <- list()

for (mut in MUT_ORDER) {
  for (eco in c("Coastal","Forest","Guinea savannah")) {
    sub <- mut_df %>%
      filter(as.character(Mutation)==mut, as.character(Ecology)==eco)
    if (nrow(sub)<5) next

    if (mut %in% PFCRT_EXCL) {
      for (yr in c("2018","2023")) {
        ys <- sub %>% filter(as.character(Year)==yr)
        if (!nrow(ys)) next
        desc_results[[length(desc_results)+1]] <- data.frame(
          Mutation=mut, Ecology=eco, Year=yr,
          N_total=nrow(ys), N_carriers=sum(ys$Carrier),
          Freq=round(sum(ys$Carrier)/nrow(ys),4),
          Note="Logistic regression not fitted: near-complete separation",
          stringsAsFactors=FALSE)
      }
      message("  Descriptive: ",mut," / ",eco); next
    }

    if (length(unique(sub$Carrier))<2) {
      message("  Skipped (no variation): ",mut," / ",eco); next
    }

    tryCatch({
      fit <- logistf(Carrier~Year, data=sub, firth=TRUE, pl=TRUE)
      idx <- which(names(coef(fit))=="Year2023")
      if (!length(idx)) return(NULL)
      reg_results[[length(reg_results)+1]] <- data.frame(
        Mutation=mut, Ecology=eco,
        OR       =round(exp(coef(fit)[idx]),3),
        CI_Lower =round(exp(fit$ci.lower[idx]),3),
        CI_Upper =round(exp(fit$ci.upper[idx]),3),
        P_value  =round(fit$prob[idx],4),
        Significant=fit$prob[idx]<0.05,
        N_total  =nrow(sub),
        N_carriers=sum(sub$Carrier),
        stringsAsFactors=FALSE)
      message("  Fitted: ",mut," / ",eco,
              " (n=",nrow(sub),", carriers=",sum(sub$Carrier),")")
    }, error=function(e) message("  ERROR: ",mut," / ",eco," — ",e$message))
  }
}

reg_df <- bind_rows(reg_results) %>%
  mutate(Mutation=factor(Mutation,levels=MUT_ORDER),
         Ecology =factor(Ecology, levels=c("Coastal","Forest","Guinea savannah")),
         Gene    =factor(GENE_MAP[as.character(Mutation)],
                         levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps"))) %>%
  arrange(Gene,Mutation,Ecology)

desc_df <- bind_rows(desc_results) %>%
  mutate(Mutation=factor(Mutation,levels=MUT_ORDER),
         Ecology =factor(Ecology, levels=c("Coastal","Forest","Guinea savannah")))

message("  Regression results: ",nrow(reg_df)," rows")
message("  Descriptive rows:   ",nrow(desc_df))

# ── 6. Forest plot ────────────────────────────────────────────────────────────
message("Generating forest plot...")
ZONE_COL <- c("Coastal"="#2166ac","Forest"="#4dac26","Guinea savannah"="#d6604d")
pdat <- reg_df %>%
  mutate(ML=sub("pf","",as.character(Mutation)),
         ML=factor(ML,levels=rev(sub("pf","",MUT_ORDER))),
         sig=if_else(P_value<0.05,"*",""))

p <- ggplot(pdat,
    aes(x=OR,y=ML,xmin=CI_Lower,xmax=CI_Upper,
        colour=Ecology,shape=Ecology))+
  geom_vline(xintercept=1,colour="black",linewidth=0.6)+
  geom_errorbarh(height=0,linewidth=0.7,alpha=0.85,
                 position=position_dodge(0.6))+
  geom_point(size=2.6,alpha=0.95,position=position_dodge(0.6))+
  geom_text(aes(x=CI_Upper,label=sig),
            position=position_dodge(0.6),
            hjust=-0.3,size=4,colour="black",fontface="bold")+
  scale_x_log10(breaks=c(0.1,0.25,0.5,1,2,4,10),
    labels=c("0.1","0.25","0.5","1","2","4","10"),
    limits=c(0.05,30))+
  scale_colour_manual(values=ZONE_COL,name="Ecological Zone")+
  scale_shape_manual(values=c(16,17,15),name="Ecological Zone")+
  labs(title="Year Effect on Drug Resistance Carrier Status (2023 vs 2018)",
       subtitle="Firth penalised logistic | Carrier ~ Year | per Ecological Zone",
       x="Odds Ratio (log scale)",
       caption=paste0("OR > 1 = higher carrier odds in 2023 vs 2018.\n",
         "* p < 0.05 (Firth LRT). CIs: 95% profile likelihood.\n",
         "pfcrt excluded — see descriptive table. Transmission collapsed."))+
  theme_bw(base_size=10)+theme(
    panel.grid.major.y=element_line(colour="grey92",linewidth=0.3),
    panel.grid.major.x=element_line(colour="grey85",linewidth=0.3),
    panel.grid.minor=element_blank(),
    axis.text.y=element_text(size=9),axis.text.x=element_text(size=8),
    axis.title.x=element_text(size=9),axis.title.y=element_blank(),
    legend.position="top",legend.title=element_text(face="bold",size=9),
    plot.title=element_text(face="bold",size=12),
    plot.subtitle=element_text(size=9,colour="grey40"),
    plot.caption=element_text(size=7,colour="grey50"))

fp <- file.path("Results/Logistic_Regression","forest_year_effect.png")
ggsave(fp,p,width=10,height=8,dpi=180)
message("  Saved: ",fp)

# ── 7. Excel ──────────────────────────────────────────────────────────────────
message("Writing Excel...")
BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
CH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
DE <- createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=9)
DO <- createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=9)
SG <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=9)
OR_STY <- createStyle(numFmt="0.000",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)
PV_STY <- createStyle(numFmt="0.0000",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)
GR_STY <- createStyle(textDecoration="italic",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)
PC_STY <- createStyle(numFmt="0.00%",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)

wb <- createWorkbook()

# Sheet 1: regression results
addWorksheet(wb,"Logistic_Regression_Results")
t1 <- reg_df %>%
  mutate(across(c(Mutation,Ecology,Gene),as.character)) %>%
  select(Gene,Mutation,Ecology,OR,CI_Lower,CI_Upper,P_value,
         Significant,N_total,N_carriers)
nc<-ncol(t1); nr<-nrow(t1)
or_cols <- which(names(t1)%in%c("OR","CI_Lower","CI_Upper"))
pv_col  <- which(names(t1)=="P_value")
mergeCells(wb,"Logistic_Regression_Results",cols=1:nc,rows=1)
writeData(wb,"Logistic_Regression_Results",
  "Firth Logistic Regression — Year Effect (2023 vs 2018) | Carrier ~ Year | per Ecology",
  startRow=1,startCol=1)
addStyle(wb,"Logistic_Regression_Results",BH,rows=1,cols=1:nc,gridExpand=TRUE)
setRowHeights(wb,"Logistic_Regression_Results",rows=1,heights=22)
writeData(wb,"Logistic_Regression_Results",t1,startRow=2,startCol=1,colNames=TRUE)
addStyle(wb,"Logistic_Regression_Results",CH,rows=2,cols=1:nc,gridExpand=TRUE)
setRowHeights(wb,"Logistic_Regression_Results",rows=2,heights=30)
for (r in seq_len(nr)) {
  is_sig <- isTRUE(t1$Significant[r])
  s <- if(is_sig) SG else if(r%%2==0) DE else DO
  addStyle(wb,"Logistic_Regression_Results",s,rows=r+2,cols=1:nc,gridExpand=TRUE)
  if(!is_sig) {
    addStyle(wb,"Logistic_Regression_Results",OR_STY,rows=r+2,cols=or_cols,gridExpand=TRUE)
    addStyle(wb,"Logistic_Regression_Results",PV_STY,rows=r+2,cols=pv_col)
  }
}
freezePane(wb,"Logistic_Regression_Results",firstActiveRow=3)
setColWidths(wb,"Logistic_Regression_Results",cols=1:nc,
  widths=c(10,18,10,8,10,10,9,11,9,11))

# Sheet 2: pfcrt descriptive
addWorksheet(wb,"pfcrt_Descriptive")
t2 <- desc_df %>%
  mutate(across(c(Mutation,Ecology),as.character)) %>%
  select(Mutation,Ecology,Year,N_total,N_carriers,Freq,Note)
nc2<-ncol(t2); nr2<-nrow(t2)
pc_col <- which(names(t2)=="Freq")
mergeCells(wb,"pfcrt_Descriptive",cols=1:nc2,rows=1)
writeData(wb,"pfcrt_Descriptive",
  "pfcrt Mutations — Descriptive Carrier Frequency (Logistic Regression Not Fitted)",
  startRow=1,startCol=1)
addStyle(wb,"pfcrt_Descriptive",BH,rows=1,cols=1:nc2,gridExpand=TRUE)
setRowHeights(wb,"pfcrt_Descriptive",rows=1,heights=22)
writeData(wb,"pfcrt_Descriptive",t2,startRow=2,startCol=1,colNames=TRUE)
addStyle(wb,"pfcrt_Descriptive",CH,rows=2,cols=1:nc2,gridExpand=TRUE)
setRowHeights(wb,"pfcrt_Descriptive",rows=2,heights=30)
for (r in seq_len(nr2)) {
  s <- if(r%%2==0) DE else DO
  addStyle(wb,"pfcrt_Descriptive",s,rows=r+2,cols=1:nc2,gridExpand=TRUE)
  addStyle(wb,"pfcrt_Descriptive",GR_STY,rows=r+2,cols=nc2)
  addStyle(wb,"pfcrt_Descriptive",PC_STY,rows=r+2,cols=pc_col)
}
freezePane(wb,"pfcrt_Descriptive",firstActiveRow=3)
setColWidths(wb,"pfcrt_Descriptive",cols=1:nc2,widths=c(16,10,7,9,11,10,55))

# Sheet 3: forest plot
addWorksheet(wb,"Forest_Year_Effect"); nc3<-14
mergeCells(wb,"Forest_Year_Effect",cols=1:nc3,rows=1)
writeData(wb,"Forest_Year_Effect",
  "Figure: Year Effect ORs (2023 vs 2018) per Mutation and Ecological Zone",
  startRow=1,startCol=1)
addStyle(wb,"Forest_Year_Effect",BH,rows=1,cols=1:nc3,gridExpand=TRUE)
setRowHeights(wb,"Forest_Year_Effect",rows=1,heights=22)
insertImage(wb,"Forest_Year_Effect",fp,startRow=2,startCol=1,
  width=10,height=8,units="in")

saveWorkbook(wb,"Results/Logistic_Regression_Results.xlsx",overwrite=TRUE)
message("Saved: Results/Logistic_Regression_Results.xlsx")
message("Done.")
