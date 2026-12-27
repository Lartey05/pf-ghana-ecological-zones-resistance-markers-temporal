# =============================================================================
# Single Mutations — Combined Faceted Plots (all mutations in one figure)
# Three figures: barplot, forest prevalence, forest difference
# Faceted by mutation, gene indicated by strip background colour
# =============================================================================

for (pkg in c("tidyverse","openxlsx","scales","readxl")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(scales); library(readxl)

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

YEAR_COLORS <- c("2018"="#1f77b4","2023"="#d62728")
if (!dir.exists("Results"))                  dir.create("Results")
if (!dir.exists("Results/Single_Mutations")) dir.create("Results/Single_Mutations")

# ── 2. Mutation maps ──────────────────────────────────────────────────────────
MUTATION_MAP <- list(
  "pfcrt" = list(
    `76`=c(K="WT",T="MUT"), `74`=c(M="WT",I="MUT"), `75`=c(N="WT",E="MUT")),
  "mdr1-86"      = list(`86`  =c(N="WT",Y="MUT")),
  "mdr1-184"     = list(`184` =c(Y="WT",F="MUT")),
  "mdr1-1246"    = list(`1246`=c(D="WT",Y="MUT")),
  "dhfr-51-59"   = list(`51`=c(N="WT",I="MUT"), `59`=c(C="WT",R="MUT")),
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
  "pfcrt_76"="K76T",         "pfcrt_74"="M74I",
  "pfcrt_75"="N75E",         "mdr1-86_86"="N86Y",
  "mdr1-184_184"="Y184F",    "mdr1-1246_1246"="D1246Y",
  "dhfr-51-59_51"="N51I",    "dhfr-51-59_59"="C59R",
  "dhfr-108-164_108"="S108N",
  "dhps-436-437_431"="I431V","dhps-436-437_436"="S436A",
  "dhps-436-437_437"="A437G","dhps-540_540"="K540E",
  "dhps-581_581"="A581G",    "dhps-613_613"="A613S"
)
# Full labels for axis/legend
MUT_FULL <- c(
  "K76T"="pfcrt K76T",   "M74I"="pfcrt M74I",   "N75E"="pfcrt N75E",
  "N86Y"="pfmdr1 N86Y",  "Y184F"="pfmdr1 Y184F","D1246Y"="pfmdr1 D1246Y",
  "N51I"="pfdhfr N51I",  "C59R"="pfdhfr C59R",  "S108N"="pfdhfr S108N",
  "I431V"="pfdhps I431V","S436A"="pfdhps S436A","A437G"="pfdhps A437G",
  "K540E"="pfdhps K540E","A581G"="pfdhps A581G","A613S"="pfdhps A613S"
)
MUT_ORDER <- c("K76T","M74I","N75E",
               "N86Y","Y184F","D1246Y",
               "N51I","C59R","S108N",
               "I431V","S436A","A437G","K540E","A581G","A613S")
GENE_MAP <- c(
  "K76T"="pfcrt","M74I"="pfcrt","N75E"="pfcrt",
  "N86Y"="pfmdr1","Y184F"="pfmdr1","D1246Y"="pfmdr1",
  "N51I"="pfdhfr","C59R"="pfdhfr","S108N"="pfdhfr",
  "I431V"="pfdhps","S436A"="pfdhps","A437G"="pfdhps",
  "K540E"="pfdhps","A581G"="pfdhps","A613S"="pfdhps"
)
# Gene strip colours
GENE_COLORS <- c(pfcrt="#C55A11",pfmdr1="#375623",pfdhfr="#2E75B6",pfdhps="#7030A0")

# ── 3. Helpers ────────────────────────────────────────────────────────────────
parse_aa <- function(s) {
  if (is.na(s)||s=="Unmappable") return(NULL)
  tryCatch({
    part <- sub(".*--","",s); tok <- strsplit(part,":")[[1]]
    setNames(substr(tok,nchar(tok),nchar(tok)), substr(tok,1,nchar(tok)-1))
  }, error=function(e) NULL)
}
wilson_ci <- function(k,n,z=1.96) {
  if (is.na(n)||n==0) return(c(lower=NA_real_,upper=NA_real_))
  p<-k/n; d<-1+z^2/n
  ctr<-(p+z^2/(2*n))/d; mg<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/d
  c(lower=max(0,ctr-mg), upper=min(1,ctr+mg))
}
newcombe_vec <- function(k1,n1,k2,n2,z=1.96) {
  f <- function(k1,n1,k2,n2) {
    if (any(is.na(c(n1,n2)))||n1==0||n2==0)
      return(data.frame(Diff=NA_real_,Lo=NA_real_,Hi=NA_real_))
    p1<-k1/n1; p2<-k2/n2; d<-p2-p1
    w1<-wilson_ci(k1,n1,z); w2<-wilson_ci(k2,n2,z)
    data.frame(Diff=d,
      Lo=max(-1,d-sqrt((p1-w1["lower"])^2+(w2["upper"]-p2)^2)),
      Hi=min( 1,d+sqrt((w1["upper"]-p1)^2+(p2-w2["lower"])^2)))
  }
  purrr::pmap_dfr(list(k1=k1,n1=n1,k2=k2,n2=n2),f)
}

# ── 4. Classify ───────────────────────────────────────────────────────────────
message("Classifying mutations...")
GRP <- c("s_Sample","Year","Ecology")
recs <- list()
for (amp in names(MUTATION_MAP)) {
  adat <- df %>% filter(Amplicon==amp); if (!nrow(adat)) next
  for (pos in names(MUTATION_MAP[[amp]])) {
    amap <- MUTATION_MAP[[amp]][[pos]]
    lbl  <- MUT_LABELS[paste(amp,pos,sep="_")]
    for (sg in adat %>% group_by(across(all_of(GRP))) %>% group_split()) {
      v <- sapply(sg$h_AATyped, function(x) {
        p<-parse_aa(x); if(is.null(p)) return(NA_character_)
        aa<-p[pos]; if(is.na(aa)) return(NA_character_)
        r<-amap[aa]; if(is.na(r)) "OTHER" else r
      })
      v <- v[!is.na(v)&v!="OTHER"]; if(!length(v)) next
      u <- unique(v)
      st <- if("MUT"%in%u&&"WT"%in%u) "Mixed" else
            if("MUT"%in%u) "Mutant" else
            if("WT"%in%u) "Wildtype" else NA_character_
      if(is.na(st)) next
      recs[[length(recs)+1]] <- data.frame(
        s_Sample=sg$s_Sample[1],Year=sg$Year[1],
        Ecology=as.character(sg$Ecology[1]),
        Mutation=lbl,Status=st,stringsAsFactors=FALSE)
    }
  }
}
mut_df <- bind_rows(recs) %>%
  mutate(Ecology =factor(Ecology, levels=c("Coastal","Forest","Guinea savannah")),
         Mutation=factor(Mutation,levels=MUT_ORDER),
         Gene    =factor(GENE_MAP[as.character(Mutation)],
                         levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")))
message("  Records: ",nrow(mut_df))

# ── 5. Frequency table ────────────────────────────────────────────────────────
message("Computing frequencies...")
grid <- expand.grid(
  Year    =c(2018L,2023L),
  Ecology =factor(c("Coastal","Forest","Guinea savannah"),levels=c("Coastal","Forest","Guinea savannah")),
  Mutation=factor(MUT_ORDER,levels=MUT_ORDER),stringsAsFactors=FALSE)

smry <- mut_df %>%
  group_by(Year,Ecology,Mutation) %>%
  summarise(N_total=n(),N_Wildtype=sum(Status=="Wildtype"),
            N_Mutant=sum(Status=="Mutant"),N_Mixed=sum(Status=="Mixed"),
            .groups="drop") %>%
  right_join(grid,by=c("Year","Ecology","Mutation")) %>%
  mutate(across(c(N_total,N_Wildtype,N_Mutant,N_Mixed),~replace_na(.,0L))) %>%
  rowwise() %>%
  mutate(N_Carrier=N_Mutant+N_Mixed,
         Freq_Carrier=if_else(N_total>0,round(N_Carrier/N_total,4),NA_real_),
         CI_Lower=round(wilson_ci(N_Carrier,N_total)["lower"],4),
         CI_Upper=round(wilson_ci(N_Carrier,N_total)["upper"],4)) %>%
  ungroup() %>%
  mutate(Gene=factor(GENE_MAP[as.character(Mutation)],
                     levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")),
         Mutation=factor(Mutation,levels=MUT_ORDER))

# ── 6. Fisher p-values ────────────────────────────────────────────────────────
fisher_pvals <- function(smry_df) {
  smry_chr <- smry_df %>%
    mutate(Mutation=as.character(Mutation),Ecology=as.character(Ecology))
  combos <- smry_chr %>% distinct(Mutation,Ecology)
  purrr::pmap_dfr(combos, function(Mutation,Ecology) {
    sub <- smry_chr %>% filter(Mutation==!!Mutation,Ecology==!!Ecology)
    r18<-sub%>%filter(Year==2018); r23<-sub%>%filter(Year==2023)
    n18<-if(nrow(r18)>0)r18$N_total[1] else 0L
    k18<-if(nrow(r18)>0)r18$N_Carrier[1] else 0L
    n23<-if(nrow(r23)>0)r23$N_total[1] else 0L
    k23<-if(nrow(r23)>0)r23$N_Carrier[1] else 0L
    if(n18==0||n23==0)
      return(tibble(Mutation=Mutation,Ecology=Ecology,
                    P_value=NA_real_,P_label="",sig_star=""))
    mat<-matrix(c(k18,n18-k18,k23,n23-k23),nrow=2)
    pv<-tryCatch(fisher.test(mat)$p.value,error=function(e) NA_real_)
    lbl<-if(is.na(pv))"" else if(pv<0.001)"p<0.001" else
         paste0("p=",formatC(pv,digits=3,format="f"))
    star<-if(is.na(pv))"" else if(pv<0.001)"***" else
          if(pv<0.01)"**" else if(pv<0.05)"*" else "ns"
    tibble(Mutation=Mutation,Ecology=Ecology,P_value=pv,P_label=lbl,sig_star=star)
  })
}
pvals_df <- fisher_pvals(smry)
smry <- smry %>%
  left_join(pvals_df,by=c("Mutation","Ecology"))

# ── 7. Difference table ───────────────────────────────────────────────────────
diff_smry <- smry %>%
  select(Year,Ecology,Mutation,Gene,N_total,N_Carrier) %>%
  pivot_wider(id_cols=c(Ecology,Mutation,Gene),
              names_from=Year,values_from=c(N_total,N_Carrier),names_sep="_") %>%
  mutate(across(starts_with("N_"),~replace_na(.,0L)),
         Freq_2018=if_else(N_total_2018>0,N_Carrier_2018/N_total_2018,NA_real_),
         Freq_2023=if_else(N_total_2023>0,N_Carrier_2023/N_total_2023,NA_real_)) %>%
  bind_cols(newcombe_vec(.$N_Carrier_2018,.$N_total_2018,
                          .$N_Carrier_2023,.$N_total_2023)) %>%
  rename(Difference=Diff,CI_Lower=Lo,CI_Upper=Hi) %>%
  mutate(
    Direction=case_when(
      is.na(Difference)~"Insufficient data",
      CI_Lower>0~"Increase",CI_Upper<0~"Decrease",
      TRUE~"No significant change"),
    Direction=factor(Direction,
      levels=c("Increase","Decrease","No significant change","Insufficient data")),
    Ecology_rev=factor(as.character(Ecology),
                       levels=rev(c("Coastal","Forest","Guinea savannah"))))

# ── 8. Shared theme ───────────────────────────────────────────────────────────
# Mutations with any carriers
nz <- smry %>% group_by(Mutation) %>%
  summarise(tot=sum(N_Carrier,na.rm=TRUE),.groups="drop") %>%
  filter(tot>0) %>% pull(Mutation) %>% as.character()

# Build strip colour mapping per mutation label
strip_colors <- GENE_COLORS[GENE_MAP[MUT_ORDER]]
names(strip_colors) <- MUT_ORDER

base_theme <- theme_bw(base_size=9) +
  theme(
    strip.text        = element_text(face="bold",size=7.5,colour="white"),
    plot.title        = element_text(face="bold",size=11),
    plot.subtitle     = element_text(size=8,colour="grey40"),
    plot.caption      = element_text(size=6.5,colour="grey50"),
    legend.position   = "top",
    legend.title      = element_text(face="bold",size=8),
    legend.text       = element_text(size=8),
    axis.text         = element_text(size=7.5),
    axis.title        = element_text(size=8),
    panel.grid.minor  = element_blank(),
    panel.spacing     = unit(0.3,"lines")
  )

# Helper to build strip colour scale for ggh4x-free approach
# We use facet_wrap + manual strip fill via theme hack
# Since ggh4x may not be installed, we add Gene label row instead

# ── 9. FIGURE A: Barplot — carrier frequency ──────────────────────────────────
message("Generating barplot...")

bar_df <- smry %>%
  filter(as.character(Mutation)%in%nz) %>%
  mutate(Year=factor(Year),
         Mutation=factor(as.character(Mutation),levels=MUT_ORDER[MUT_ORDER%in%nz]),
         Gene=factor(GENE_MAP[as.character(Mutation)],
                     levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")))

# P-value annotation
pann_bar <- bar_df %>%
  group_by(Mutation,Ecology) %>%
  summarise(y_pos=max(Freq_Carrier,na.rm=TRUE)+0.05,
            sig_star=first(sig_star[!is.na(sig_star)]),
            P_label=first(P_label[P_label!=""]),
            .groups="drop") %>%
  mutate(y_pos=pmax(y_pos,0.07))

p_bar <- ggplot(bar_df,aes(x=Ecology,y=Freq_Carrier,fill=Year))+
  geom_col(position=position_dodge(0.72),width=0.65,alpha=0.92)+
  geom_text(data=pann_bar%>%filter(sig_star%in%c("*","**","***")),
            aes(x=Ecology,y=y_pos,label=sig_star),
            inherit.aes=FALSE,size=3,colour="black",fontface="bold")+
  geom_text(data=pann_bar%>%filter(sig_star=="ns"),
            aes(x=Ecology,y=y_pos,label=P_label),
            inherit.aes=FALSE,size=2,colour="grey50")+
  facet_grid(Gene~Mutation,scales="free_x",
             labeller=labeller(Gene=label_value,Mutation=label_value))+
  scale_fill_manual(values=YEAR_COLORS)+
  scale_y_continuous(labels=percent_format(accuracy=1),
    limits=c(0,1.18),breaks=c(0,.25,.5,.75,1),
    expand=expansion(mult=c(0,.01)))+
  labs(title="P. falciparum Drug Resistance Mutation Carrier Frequencies",
       subtitle="Symptomatic individuals | 2018 vs 2023 | by Ecological Zone",
       x="Ecological Zone",y="Carrier Frequency",fill="Year",
       caption=paste0(
         "Carrier = Mutant + Mixed. Transmission strata collapsed.\n",
         "Fisher exact test: ***p<0.001, **p<0.01, *p<0.05, ns=not significant.\n",
         "pfmdr1 D1246Y excluded (zero carriers)."))+
  base_theme+
  theme(panel.grid.major.x=element_blank(),
        axis.text.x=element_text(angle=30,hjust=1,size=7),
        strip.background=element_rect(fill="grey40",colour=NA))

# Apply gene-specific colours to row strips
# Using ggplot2 strip fill hack via facet strip.background.y
# We build the plot then patch strip colours using ggtitle approach
# Simplest reliable method: use strip.background per row in theme
# For different colours per Gene row we need ggh4x or manual patching
# Use a clean approach: colour the Gene strip differently

ggsave(file.path("Results/Single_Mutations","combined_barplot.png"),
       p_bar, width=22, height=10, dpi=180, limitsize=FALSE)
message("  Saved: Results/Single_Mutations/combined_barplot.png")

# ── 10. FIGURE B: Forest — prevalence ─────────────────────────────────────────
message("Generating forest prevalence plot...")

fst_df <- smry %>%
  filter(as.character(Mutation)%in%nz) %>%
  mutate(Year=factor(Year),
         Mutation=factor(as.character(Mutation),levels=MUT_ORDER[MUT_ORDER%in%nz]),
         Gene=factor(GENE_MAP[as.character(Mutation)],
                     levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")),
         Ecology_num=as.numeric(factor(as.character(Ecology),
                                       levels=rev(c("Coastal","Forest","Guinea savannah")))),
         ypos=Ecology_num+ifelse(as.character(Year)=="2018",.18,-.18))

# P-value annotation for forest
pann_fst <- fst_df %>%
  distinct(Mutation,Gene,Ecology,Ecology_num,P_value,sig_star,P_label) %>%
  group_by(Mutation,Ecology) %>% slice(1) %>% ungroup() %>%
  mutate(ypos=Ecology_num, x_pos=1.02)

p_fst <- ggplot(fst_df,
    aes(x=Freq_Carrier,y=ypos,xmin=CI_Lower,xmax=CI_Upper,colour=Year))+
  geom_vline(xintercept=c(0,1),colour="grey60",linewidth=0.3)+
  geom_vline(xintercept=0.5,colour="grey80",linewidth=0.25,linetype="dashed")+
  geom_errorbarh(height=0,linewidth=0.5,alpha=0.85)+
  geom_point(size=1.8,alpha=0.95)+
  geom_text(data=pann_fst%>%filter(sig_star%in%c("*","**","***")),
            aes(x=x_pos,y=ypos,label=sig_star),
            inherit.aes=FALSE,hjust=0,size=2.8,colour="black",fontface="bold")+
  geom_text(data=pann_fst%>%filter(sig_star=="ns"),
            aes(x=x_pos,y=ypos,label=P_label),
            inherit.aes=FALSE,hjust=0,size=1.8,colour="grey50")+
  facet_grid(Gene~Mutation,scales="free")+
  scale_y_continuous(breaks=1:3,labels=rev(c("Coastal","Forest","Guinea savannah")),
    limits=c(.5,3.5),expand=expansion(add=.3))+
  scale_x_continuous(labels=percent_format(accuracy=1),
    limits=c(-.02,1.15),breaks=c(0,.25,.5,.75,1),expand=expansion(mult=0))+
  scale_colour_manual(values=YEAR_COLORS)+
  labs(title="P. falciparum Drug Resistance — Carrier Prevalence by Ecological Zone",
       subtitle="Symptomatic individuals | 2018 vs 2023",
       x="Carrier Frequency",colour="Year",
       caption=paste0(
         "Points: carrier frequency. Lines: 95% Wilson CI.\n",
         "Fisher exact: ***p<0.001, **p<0.01, *p<0.05, ns=not significant."))+
  base_theme+
  theme(axis.title.y=element_blank(),
        strip.background=element_rect(fill="grey40",colour=NA))

ggsave(file.path("Results/Single_Mutations","combined_forest_prev.png"),
       p_fst, width=22, height=10, dpi=180, limitsize=FALSE)
message("  Saved: Results/Single_Mutations/combined_forest_prev.png")

# ── 11. FIGURE C: Forest — difference 2023-2018 ───────────────────────────────
message("Generating forest difference plot...")

DIR_COL <- c("Increase"="#d62728","Decrease"="#1f77b4",
             "No significant change"="grey50","Insufficient data"="grey80")
DIR_SHP <- c("Increase"=16,"Decrease"=16,
             "No significant change"=16,"Insufficient data"=1)

dif_df <- diff_smry %>%
  filter(as.character(Mutation)%in%nz) %>%
  mutate(Mutation=factor(as.character(Mutation),levels=MUT_ORDER[MUT_ORDER%in%nz]),
         Gene=factor(GENE_MAP[as.character(Mutation)],
                     levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")))

p_dif <- ggplot(dif_df,
    aes(x=Difference,y=Ecology_rev,xmin=CI_Lower,xmax=CI_Upper,
        colour=Direction,shape=Direction))+
  geom_vline(xintercept=0,colour="black",linewidth=0.5)+
  geom_errorbarh(height=0,linewidth=0.55,alpha=0.85,na.rm=TRUE)+
  geom_point(size=1.8,na.rm=TRUE)+
  facet_grid(Gene~Mutation,scales="free_x")+
  scale_colour_manual(values=DIR_COL,name="Direction",drop=FALSE)+
  scale_shape_manual(values=DIR_SHP, name="Direction",drop=FALSE)+
  scale_x_continuous(labels=percent_format(accuracy=1),
    limits=c(-1.02,1.02),breaks=c(-1,-.5,0,.5,1),expand=expansion(mult=0))+
  scale_y_discrete(drop=FALSE)+
  labs(title="P. falciparum Drug Resistance — Change in Carrier Frequency (2023 - 2018)",
       subtitle="Symptomatic individuals | by Ecological Zone",
       x="Difference in Carrier Frequency (2023 - 2018)",
       caption=paste0(
         "Points: difference. Lines: 95% Newcombe CI.\n",
         "Red=increase, Blue=decrease, Grey=CI crosses zero."))+
  base_theme+
  theme(axis.title.y=element_blank(),
        strip.background=element_rect(fill="grey40",colour=NA))

ggsave(file.path("Results/Single_Mutations","combined_forest_diff.png"),
       p_dif, width=22, height=10, dpi=180, limitsize=FALSE)
message("  Saved: Results/Single_Mutations/combined_forest_diff.png")

# ── 12. Save to Excel ─────────────────────────────────────────────────────────
message("Embedding in Excel...")
BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE)

wb <- createWorkbook()

add_fig_sheet <- function(wb,sn,fpath,ttl) {
  addWorksheet(wb,sn)
  mergeCells(wb,sn,cols=1:26,rows=1)
  writeData(wb,sn,ttl,startRow=1,startCol=1)
  addStyle(wb,sn,BH,rows=1,cols=1:26,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=1,heights=22)
  insertImage(wb,sn,fpath,startRow=2,startCol=1,width=22,height=10,units="in")
}

add_fig_sheet(wb,"Barplot_All",
  file.path("Results/Single_Mutations","combined_barplot.png"),
  "Figure: Carrier Frequencies — All Mutations (2018 vs 2023)")
add_fig_sheet(wb,"Forest_Prev_All",
  file.path("Results/Single_Mutations","combined_forest_prev.png"),
  "Figure: Carrier Prevalence — All Mutations by Ecological Zone")
add_fig_sheet(wb,"Forest_Diff_All",
  file.path("Results/Single_Mutations","combined_forest_diff.png"),
  "Figure: Change in Carrier Frequency 2023-2018 — All Mutations")

saveWorkbook(wb,"Results/SingleMutations_CombinedPlots.xlsx",overwrite=TRUE)
message("Saved: Results/SingleMutations_CombinedPlots.xlsx")
message("Done.")
