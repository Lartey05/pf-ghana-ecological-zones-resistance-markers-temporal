# =============================================================================
# Single Mutation Analysis — Carrier Frequencies, Barplots, Forest Plots, Excel
# Grouping: Year x Ecology (Transmission collapsed)
# Carrier frequency = (N_Mutant + N_Mixed) / N_total
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
for (pkg in c("tidyverse","openxlsx","scales","readxl")) {
  if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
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

# ── 2. Mutation maps (all directions verified against raw data) ────────────────
MUTATION_MAP <- list(
  "pfcrt" = list(
    `76`=c(K="WT",T="MUT"),  # K76T: K=wildtype, T=mutant
    `74`=c(M="WT",I="MUT"),  # M74I
    `75`=c(N="WT",E="MUT")), # N75E
  "mdr1-86"      = list(`86`  =c(N="WT",Y="MUT")),   # N86Y
  "mdr1-184"     = list(`184` =c(Y="WT",F="MUT")),   # Y184F
  "mdr1-1246"    = list(`1246`=c(D="WT",Y="MUT")),   # D1246Y
  "dhfr-51-59"   = list(`51`=c(N="WT",I="MUT"),
                         `59`=c(C="WT",R="MUT")),
  "dhfr-108-164" = list(`108` =c(S="WT",N="MUT")),   # S108N
  "dhps-436-437" = list(
    `431`=c(I="WT",V="MUT"),                          # I431V
    `436`=c(S="WT",A="MUT"),  # S436A: S=3D7 wildtype, A=mutant; rare F/Y alleles (3 samples) excluded from this call
    `437`=c(A="WT",G="MUT")),                         # A437G
  "dhps-540" = list(`540`=c(K="WT",E="MUT")),         # K540E
  "dhps-581" = list(`581`=c(A="WT",G="MUT")),         # A581G
  "dhps-613" = list(`613`=c(A="WT",S="MUT"))          # A613S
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

# ── 3. Helper functions ────────────────────────────────────────────────────────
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

# ── 4. Classify mutations per sample ──────────────────────────────────────────
# Wildtype = only WT alleles detected across all haplotypes in sample
# Mutant   = only MUT alleles detected
# Mixed    = both WT and MUT detected (polyclonal infection)
message("Classifying mutations...")
GRP <- c("s_Sample","Year","Ecology")
recs <- list()
for (amp in names(MUTATION_MAP)) {
  adat <- df %>% filter(Amplicon==amp); if (nrow(adat)==0) next
  for (pos in names(MUTATION_MAP[[amp]])) {
    amap <- MUTATION_MAP[[amp]][[pos]]
    lbl  <- MUT_LABELS[paste(amp,pos,sep="_")]
    for (sg in adat %>% group_by(across(all_of(GRP))) %>% group_split()) {
      v <- sapply(sg$h_AATyped, function(x) {
        p <- parse_aa(x); if (is.null(p)) return(NA_character_)
        aa <- p[pos];     if (is.na(aa))  return(NA_character_)
        r  <- amap[aa];   if (is.na(r))   return("OTHER") else r
      })
      v <- v[!is.na(v)&v!="OTHER"]; if (!length(v)) next
      u <- unique(v)
      st <- if ("MUT"%in%u&&"WT"%in%u) "Mixed" else
            if ("MUT"%in%u) "Mutant" else
            if ("WT"%in%u)  "Wildtype" else NA_character_
      if (is.na(st)) next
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
message("  Classified: ",nrow(mut_df)," records")

# ── 5. Carrier frequency table ────────────────────────────────────────────────
# Carrier = Mutant + Mixed  (resistant allele detected regardless of co-infection)
message("Computing carrier frequencies...")
grid <- expand.grid(
  Year    =c(2018L,2023L),
  Ecology =factor(c("Coastal","Forest","Guinea savannah"),levels=c("Coastal","Forest","Guinea savannah")),
  Mutation=factor(MUT_ORDER,levels=MUT_ORDER),stringsAsFactors=FALSE)

smry <- mut_df %>%
  group_by(Year,Ecology,Mutation) %>%
  summarise(N_total   =n(),
            N_Wildtype=sum(Status=="Wildtype"),
            N_Mutant  =sum(Status=="Mutant"),
            N_Mixed   =sum(Status=="Mixed"),
            .groups="drop") %>%
  right_join(grid,by=c("Year","Ecology","Mutation")) %>%
  mutate(across(c(N_total,N_Wildtype,N_Mutant,N_Mixed),~replace_na(.,0L))) %>%
  rowwise() %>%
  mutate(
    N_Carrier    =N_Mutant+N_Mixed,
    Freq_Wildtype=if_else(N_total>0,round(N_Wildtype/N_total,4),NA_real_),
    Freq_Carrier =if_else(N_total>0,round(N_Carrier/N_total,4), NA_real_),
    Freq_Mutant  =if_else(N_total>0,round(N_Mutant/N_total,4),  NA_real_),
    Freq_Mixed   =if_else(N_total>0,round(N_Mixed/N_total,4),   NA_real_),
    CI_Lower=round(wilson_ci(N_Carrier,N_total)["lower"],4),
    CI_Upper=round(wilson_ci(N_Carrier,N_total)["upper"],4)) %>%
  ungroup() %>%
  mutate(Gene    =factor(GENE_MAP[as.character(Mutation)],
                         levels=c("pfcrt","pfmdr1","pfdhfr","pfdhps")),
         Mutation=factor(Mutation,levels=MUT_ORDER)) %>%
  arrange(Ecology,Year,Gene,Mutation)
message("  Frequency table: ",nrow(smry)," rows")

# ── 5b. Fisher exact p-values (2018 vs 2023) per Mutation x Ecology ──────────
# 2x2 table: carriers vs non-carriers, 2018 vs 2023
fisher_pvals <- function(smry_df) {
  # Convert factors to character BEFORE passing to pmap
  # (pmap passes factor columns as integer codes, not labels)
  smry_chr <- smry_df %>%
    mutate(Mutation=as.character(Mutation),
           Ecology =as.character(Ecology))
  combos <- smry_chr %>% distinct(Mutation, Ecology)
  purrr::pmap_dfr(combos, function(Mutation, Ecology) {
    sub <- smry_chr %>%
      filter(Mutation==!!Mutation, Ecology==!!Ecology)
    r18 <- sub %>% filter(Year==2018)
    r23 <- sub %>% filter(Year==2023)
    n18 <- if(nrow(r18)>0) r18$N_total[1]   else 0L
    k18 <- if(nrow(r18)>0) r18$N_Carrier[1] else 0L
    n23 <- if(nrow(r23)>0) r23$N_total[1]   else 0L
    k23 <- if(nrow(r23)>0) r23$N_Carrier[1] else 0L
    if (n18==0 || n23==0)
      return(tibble(Mutation=Mutation, Ecology=Ecology,
                    P_value=NA_real_, P_label="", sig_star=""))
    mat <- matrix(c(k18, n18-k18, k23, n23-k23), nrow=2)
    pv  <- tryCatch(fisher.test(mat)$p.value, error=function(e) NA_real_)
    lbl <- if (is.na(pv)) "" else
           if (pv < 0.001) "p<0.001" else
           paste0("p=",formatC(pv,digits=3,format="f"))
    star <- if (is.na(pv)) "" else
            if (pv < 0.001) "***" else
            if (pv < 0.01)  "**"  else
            if (pv < 0.05)  "*"   else "ns"
    tibble(Mutation=Mutation, Ecology=Ecology,
           P_value=pv, P_label=lbl, sig_star=star)
  })
}
pvals_df <- fisher_pvals(smry)
message("  P-values computed: ",nrow(pvals_df)," comparisons")

# Join p-values into smry (same value for both Year rows per Mutation x Ecology)
smry <- smry %>%
  left_join(pvals_df, by=c("Mutation","Ecology"))

# ── 6. Difference table (2023 - 2018, Newcombe CI) ────────────────────────────
diff_smry <- smry %>%
  select(Year,Ecology,Mutation,Gene,N_total,N_Carrier) %>%
  pivot_wider(id_cols=c(Ecology,Mutation,Gene),
              names_from=Year,
              values_from=c(N_total,N_Carrier),names_sep="_") %>%
  mutate(across(starts_with("N_"),~replace_na(.,0L)),
         Freq_2018=if_else(N_total_2018>0,
                           round(N_Carrier_2018/N_total_2018,4),NA_real_),
         Freq_2023=if_else(N_total_2023>0,
                           round(N_Carrier_2023/N_total_2023,4),NA_real_)) %>%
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

# ── 7. Plot themes ────────────────────────────────────────────────────────────
bar_thm <- theme_bw(base_size=10)+theme(
  strip.background=element_rect(fill="grey92",colour="grey70"),
  strip.text=element_text(face="bold",size=9,colour="black"),
  plot.title=element_text(face="bold",size=12),
  plot.subtitle=element_text(size=9,colour="grey40"),
  plot.caption=element_text(size=7,colour="grey50"),
  legend.position="top",legend.title=element_text(face="bold"),
  axis.text.x=element_text(size=9),axis.text.y=element_text(size=8),
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  panel.spacing=unit(0.5,"lines"))
fst_thm <- theme_bw(base_size=10)+theme(
  panel.grid.major.y=element_line(colour="grey92",linewidth=0.3),
  panel.grid.major.x=element_line(colour="grey85",linewidth=0.3),
  panel.grid.minor=element_blank(),
  strip.background=element_rect(fill="grey92",colour="grey70"),
  strip.text=element_text(face="bold",size=9,colour="black"),
  axis.text.y=element_text(size=9),axis.text.x=element_text(size=8),
  axis.title.x=element_text(size=9),axis.title.y=element_blank(),
  legend.position="top",legend.title=element_text(face="bold"),
  plot.title=element_text(face="bold",size=11),
  plot.subtitle=element_text(size=9,colour="grey40"),
  plot.caption=element_text(size=7,colour="grey50"),
  panel.spacing=unit(0.5,"lines"))
DIR_COL <- c("Increase"="#d62728","Decrease"="#1f77b4",
             "No significant change"="grey50","Insufficient data"="grey80")
DIR_SHP <- c("Increase"=16,"Decrease"=16,
             "No significant change"=16,"Insufficient data"=1)

# ── 8. Generate plots ─────────────────────────────────────────────────────────
message("Generating plots...")
# Mutations with at least one carrier across all strata
nz <- smry %>% group_by(Mutation) %>%
  summarise(tot=sum(N_Carrier,na.rm=TRUE),.groups="drop") %>%
  filter(tot>0) %>% pull(Mutation) %>% as.character()
if (length(setdiff(MUT_ORDER,nz))>0)
  message("  Zero carriers: ",paste(setdiff(MUT_ORDER,nz),collapse=", "))

bar_files <- list(); prev_files <- list(); diff_files <- list()

for (gid in c("pfcrt","pfmdr1","pfdhfr","pfdhps")) {
  gmuts <- MUT_ORDER[GENE_MAP[MUT_ORDER]==gid]
  gplot <- gmuts[gmuts %in% nz]
  if (!length(gplot)) { message("  ",gid,": no carriers to plot"); next }
  nm <- length(gplot); w <- max(nm*2.5+2,7)

  lbl_fn <- function(x) sub(paste0(gid," "),"",x)

  # A. Barplot — x=Ecology, fill=Year, facet=mutation
  bdf <- smry %>%
    filter(as.character(Gene)==gid, as.character(Mutation)%in%gplot) %>%
    mutate(Year=factor(Year),
           ML=factor(lbl_fn(as.character(Mutation)),
                     levels=lbl_fn(gplot)))
  # P-value annotation — above tallest bar per Mutation x Ecology
  pann_bar <- bdf %>%
    group_by(ML,Ecology) %>%
    summarise(y_pos   =max(Freq_Carrier,na.rm=TRUE)+0.04,
              P_value =first(P_value[!is.na(P_value)]),
              sig_star=first(sig_star[!is.na(sig_star)]),
              P_label =first(P_label[P_label!=""]),
              .groups="drop") %>%
    mutate(y_pos=pmax(y_pos,0.06))

  pb <- ggplot(bdf,aes(x=Ecology,y=Freq_Carrier,fill=Year))+
    geom_col(position=position_dodge(0.72),width=0.65,alpha=0.92)+
    geom_text(data=pann_bar %>% filter(sig_star%in%c("*","**","***")),
              aes(x=Ecology,y=y_pos,label=sig_star),
              inherit.aes=FALSE,size=3.5,colour="black",fontface="bold")+
    geom_text(data=pann_bar %>% filter(sig_star=="ns"),
              aes(x=Ecology,y=y_pos,label=P_label),
              inherit.aes=FALSE,size=2.3,colour="grey50")+
    facet_wrap(~ML,nrow=1)+
    scale_fill_manual(values=YEAR_COLORS)+
    scale_y_continuous(labels=percent_format(accuracy=1),
      limits=c(0,1.15),breaks=c(0,.25,.5,.75,1),
      expand=expansion(mult=c(0,.02)))+
    labs(title=paste0("Carrier Frequency — ",gid," Mutations"),
         subtitle="Symptomatic individuals | 2018 vs 2023 | by Ecological Zone",
         x="Ecological Zone",y="Carrier Frequency",fill="Year",
         caption=paste0("Carrier = Mutant + Mixed. Transmission collapsed.\n",
           "Fisher exact: ***p<0.001, **p<0.01, *p<0.05, ns=not significant."))+
    bar_thm
  f <- file.path("Results/Single_Mutations",paste0("barplot_",gid,".png"))
  ggsave(f,pb,width=w,height=5,dpi=180,limitsize=FALSE)
  bar_files[[gid]] <- f; message("  ",f)

  # B. Forest — prevalence (x=Freq_Carrier, y=Ecology, colour=Year)
  fdf <- smry %>%
    filter(as.character(Gene)==gid, as.character(Mutation)%in%gplot) %>%
    mutate(Year=factor(Year),
           ML=factor(lbl_fn(as.character(Mutation)),levels=lbl_fn(gplot)),
           ypos=as.numeric(factor(as.character(Ecology),
                                  levels=rev(c("Coastal","Forest","Guinea savannah"))))+
                ifelse(as.character(Year)=="2018",.18,-.18))
  # P-value for forest plot — placed to right of each zone row
  pann_fst <- fdf %>%
    distinct(ML,Ecology,P_value,sig_star,P_label,ypos) %>%
    group_by(ML,Ecology) %>% slice(1) %>% ungroup() %>%
    mutate(x_pos=1.0)

  pf <- ggplot(fdf,aes(x=Freq_Carrier,y=ypos,
                       xmin=CI_Lower,xmax=CI_Upper,colour=Year))+
    geom_vline(xintercept=c(0,1),colour="grey60",linewidth=0.4)+
    geom_vline(xintercept=0.5,colour="grey80",linewidth=0.3,linetype="dashed")+
    geom_errorbarh(height=0,linewidth=0.6,alpha=0.85)+
    geom_point(size=2.4,alpha=0.95)+
    geom_text(data=pann_fst %>% filter(sig_star%in%c("*","**","***")),
              aes(x=x_pos,y=ypos,label=sig_star),
              inherit.aes=FALSE,hjust=-0.1,size=3.5,colour="black",fontface="bold")+
    geom_text(data=pann_fst %>% filter(sig_star=="ns"),
              aes(x=x_pos,y=ypos,label=P_label),
              inherit.aes=FALSE,hjust=-0.1,size=2.3,colour="grey50")+
    scale_y_continuous(breaks=1:3,labels=rev(c("Coastal","Forest","Guinea savannah")),
                       limits=c(.5,3.5),expand=expansion(add=.3))+
    scale_x_continuous(labels=percent_format(accuracy=1),
                       limits=c(-.02,1.10),breaks=c(0,.25,.5,.75,1),
                       expand=expansion(mult=0))+
    scale_colour_manual(values=YEAR_COLORS)+
    facet_wrap(~ML,nrow=1)+
    labs(title=paste0(gid," — Carrier Prevalence"),
         subtitle="Symptomatic individuals | 2018 vs 2023 | by Ecological Zone",
         x="Carrier Frequency",colour="Year",
         caption=paste0("Points: carrier freq. Lines: 95% Wilson CI.\n",
           "Fisher exact: ***p<0.001, **p<0.01, *p<0.05, ns=not significant."))+
    fst_thm
  f2 <- file.path("Results/Single_Mutations",paste0("forest_prev_",gid,".png"))
  ggsave(f2,pf,width=max(nm*2.8+2,8),height=4,dpi=180,limitsize=FALSE)
  prev_files[[gid]] <- f2; message("  ",f2)

  # C. Forest — difference (x=Difference, y=Ecology)
  ddf <- diff_smry %>%
    filter(as.character(Gene)==gid, as.character(Mutation)%in%gplot) %>%
    mutate(ML=factor(lbl_fn(as.character(Mutation)),levels=lbl_fn(gplot)))
  pd <- ggplot(ddf,aes(x=Difference,y=Ecology_rev,
                        xmin=CI_Lower,xmax=CI_Upper,
                        colour=Direction,shape=Direction))+
    geom_vline(xintercept=0,colour="black",linewidth=0.6)+
    geom_errorbarh(height=0,linewidth=0.65,alpha=0.85,na.rm=TRUE)+
    geom_point(size=2.6,na.rm=TRUE)+
    facet_wrap(~ML,nrow=1)+
    scale_colour_manual(values=DIR_COL,name="Direction",drop=FALSE)+
    scale_shape_manual(values=DIR_SHP, name="Direction",drop=FALSE)+
    scale_x_continuous(labels=percent_format(accuracy=1),
      limits=c(-1.02,1.02),breaks=c(-1,-.5,0,.5,1),
      expand=expansion(mult=0))+
    scale_y_discrete(drop=FALSE)+
    labs(title=paste0(gid," — Change in Carrier Frequency (2023 - 2018)"),
         subtitle="Symptomatic individuals | by Ecological Zone",
         x="Difference in Carrier Frequency (2023 - 2018)",
         caption="Points: difference. Lines: 95% Newcombe CI. Red=increase, Blue=decrease.")+
    fst_thm
  f3 <- file.path("Results/Single_Mutations",paste0("forest_diff_",gid,".png"))
  ggsave(f3,pd,width=max(nm*2.8+2,8),height=4,dpi=180,limitsize=FALSE)
  diff_files[[gid]] <- f3; message("  ",f3)
}

# ── 9. Excel workbook ─────────────────────────────────────────────────────────
message("Writing Excel...")
BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=11,wrapText=TRUE)
CH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
DE <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)
DO <- createStyle(halign="center",valign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)
PE <- createStyle(numFmt="0.00%",halign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)
PO <- createStyle(numFmt="0.00%",halign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)
ZS <- createStyle(textDecoration="italic",halign="center",borderStyle="thin",
  fontName="Arial",fontSize=9)

write_tbl <- function(wb,sn,dat,ttl,pcols=NULL) {
  addWorksheet(wb,sn); nc<-ncol(dat); nr<-nrow(dat)
  mergeCells(wb,sn,cols=1:nc,rows=1)
  writeData(wb,sn,ttl,startRow=1,startCol=1)
  addStyle(wb,sn,BH,rows=1,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=1,heights=22)
  writeData(wb,sn,dat,startRow=2,startCol=1,colNames=TRUE)
  addStyle(wb,sn,CH,rows=2,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=2,heights=30)
  for (r in seq_len(nr)) {
    z <- "N_Carrier"%in%names(dat) && !is.na(dat$N_Carrier[r]) &&
         dat$N_Carrier[r]==0
    s <- if(z) ZS else if(r%%2==0) DE else DO
    sp<- if(z) ZS else if(r%%2==0) PE else PO
    addStyle(wb,sn,s,rows=r+2,cols=1:nc,gridExpand=TRUE)
    if(!is.null(pcols))
      addStyle(wb,sn,sp,rows=r+2,cols=pcols,gridExpand=TRUE)
  }
  freezePane(wb,sn,firstActiveRow=3)
}
add_fig <- function(wb,sn,fp,ttl,w,h) {
  addWorksheet(wb,sn); nc<-18
  mergeCells(wb,sn,cols=1:nc,rows=1)
  writeData(wb,sn,ttl,startRow=1,startCol=1)
  addStyle(wb,sn,BH,rows=1,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=1,heights=22)
  insertImage(wb,sn,fp,startRow=2,startCol=1,width=w,height=h,units="in")
}

wb <- createWorkbook()

# Sheet 1: Frequency table
t1 <- smry %>%
  mutate(across(c(Ecology,Mutation,Gene),as.character)) %>%
  select(Year,Ecology,Gene,Mutation,
         N_total,N_Wildtype,N_Mutant,N_Mixed,N_Carrier,
         Freq_Wildtype,Freq_Carrier,Freq_Mutant,Freq_Mixed,
         CI_Lower,CI_Upper,P_value)
pc1 <- which(names(t1)%in%c("Freq_Wildtype","Freq_Carrier",
                            "Freq_Mutant","Freq_Mixed","CI_Lower","CI_Upper"))
pv1 <- which(names(t1)=="P_value")
write_tbl(wb,"Carrier_Frequency",t1,
          "Single Mutation Carrier Frequency — (Year x Ecology) | Carrier = Mutant + Mixed",
          pcols=pc1)
PV_FMT <- createStyle(numFmt="0.0000",halign="center",
  borderStyle="thin",fontName="Arial",fontSize=9)
for(r in seq_len(nrow(t1)))
  if(!is.na(t1$P_value[r]))
    addStyle(wb,"Carrier_Frequency",PV_FMT,rows=r+2,cols=pv1)
setColWidths(wb,"Carrier_Frequency",cols=1:ncol(t1),
             widths=c(7,10,10,18,9,11,10,9,10,13,12,12,11,12,12,12))

# Sheet 2: Difference table
t2 <- diff_smry %>%
  mutate(across(c(Ecology,Mutation,Gene,Direction),as.character),
         Ecology=factor(Ecology,levels=c("Coastal","Forest","Guinea savannah"))) %>%
  arrange(Gene,Mutation,Ecology) %>%
  mutate(across(c(Ecology,Mutation,Gene,Direction),as.character)) %>%
  select(Ecology,Gene,Mutation,
         N_total_2018,N_Carrier_2018,Freq_2018,
         N_total_2023,N_Carrier_2023,Freq_2023,
         Difference,CI_Lower,CI_Upper,Direction) %>%
  rename(N_Carrier=N_Carrier_2018)  # needed for zero-row colouring
# restore real name after rename trick
t2 <- diff_smry %>%
  mutate(across(c(Ecology,Mutation,Gene,Direction),as.character),
         Ecology=factor(Ecology,levels=c("Coastal","Forest","Guinea savannah"))) %>%
  arrange(Gene,Mutation,Ecology) %>%
  mutate(across(c(Ecology,Mutation,Gene,Direction),as.character),
         N_Carrier=N_Carrier_2018+N_Carrier_2023) %>%
  select(Ecology,Gene,Mutation,
         N_total_2018,N_Carrier_2018,Freq_2018,
         N_total_2023,N_Carrier_2023,Freq_2023,
         Difference,CI_Lower,CI_Upper,Direction,N_Carrier)
pc2 <- which(names(t2)%in%c("Freq_2018","Freq_2023",
                              "Difference","CI_Lower","CI_Upper"))
write_tbl(wb,"Difference_2023_minus_2018",t2,
  "Change in Carrier Frequency 2023 - 2018 (Newcombe 95% CI)",pcols=pc2)
setColWidths(wb,"Difference_2023_minus_2018",cols=1:ncol(t2),
  widths=c(10,10,18,11,12,11,11,12,11,12,11,11,22,10))

# Barplot sheets
for (gid in names(bar_files)) {
  nm <- length(MUT_ORDER[GENE_MAP[MUT_ORDER]==gid & MUT_ORDER%in%nz])
  add_fig(wb,paste0("Barplot_",gid),bar_files[[gid]],
    paste0(gid," Carrier Frequencies (Blue=2018, Red=2023)"),
    max(nm*2.5+2,7),5)
}
# Forest prevalence sheets
for (gid in names(prev_files)) {
  nm <- length(MUT_ORDER[GENE_MAP[MUT_ORDER]==gid & MUT_ORDER%in%nz])
  add_fig(wb,paste0("Forest_Prev_",gid),prev_files[[gid]],
    paste0(gid," Carrier Prevalence by Zone"),max(nm*2.8+2,8),4)
}
# Forest difference sheets
for (gid in names(diff_files)) {
  nm <- length(MUT_ORDER[GENE_MAP[MUT_ORDER]==gid & MUT_ORDER%in%nz])
  add_fig(wb,paste0("Forest_Diff_",gid),diff_files[[gid]],
    paste0(gid," Change in Frequency 2023-2018"),max(nm*2.8+2,8),4)
}

# Methods sheet
addWorksheet(wb,"Methods")
# Methods notes written row by row to avoid tribble type issues
mn_txt <- c(
  "Single Mutation Carrier Frequency Analysis",
  "",
  "Grouping: Year x Ecology. Transmission strata collapsed.",
  "Six cells: Coastal 2018, Coastal 2023, Forest 2018, Forest 2023, Guinea savannah 2018, Guinea savannah 2023.",
  "",
  "Carrier definition:",
  "  Wildtype  = only WT alleles detected in the sample at that locus.",
  "  Mutant    = only resistant alleles detected.",
  "  Mixed     = both WT and resistant alleles detected (polyclonal infection).",
  "  Carrier   = Mutant + Mixed (resistant allele present in any clone counts).",
  "  Freq_Carrier = (N_Mutant + N_Mixed) / N_total",
  "  95% CI on Freq_Carrier: Wilson score method.",
  "",
  "Difference (Sheet 2):",
  "  Difference = Freq_Carrier_2023 - Freq_Carrier_2018 per Mutation x Ecology.",
  "  95% CI: Newcombe (1998) method for two independent proportions.",
  "  Increase: CI entirely above zero. Decrease: CI entirely below zero.",
  "",
  "Mutation directions (all verified against raw data):",
  "  pfcrt K76T: K=WT, T=MUT (CVMNK=wildtype, CVIET=resistant)",
  "  pfcrt M74I: M=WT, I=MUT | pfcrt N75E: N=WT, E=MUT",
  "  pfmdr1 N86Y: N=WT, Y=MUT | pfmdr1 Y184F: Y=WT, F=MUT",
  "  pfdhfr N51I: N=WT, I=MUT | pfdhfr C59R: C=WT, R=MUT | pfdhfr S108N: S=WT, N=MUT",
  "  pfdhps I431V: I=WT, V=MUT | pfdhps S436A: S=WT, A=MUT (S436F/Y alleles, n=3 samples, not called)",
  "  pfdhps A437G: A=WT, G=MUT | pfdhps K540E: K=WT, E=MUT",
  "  pfdhps A581G: A=WT, G=MUT | pfdhps A613S: A=WT, S=MUT",
  "",
  "Colour scheme: Blue=2018 (#1f77b4), Red=2023 (#d62728).")
mn_bold <- c(
  TRUE,FALSE,FALSE,FALSE,FALSE,
  TRUE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,
  TRUE,FALSE,FALSE,FALSE,FALSE,
  TRUE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE)
mn <- data.frame(txt=mn_txt, bold=mn_bold, stringsAsFactors=FALSE)
for (i in seq_len(nrow(mn))) {
  writeData(wb,"Methods",mn$txt[i],startRow=i,startCol=1)
  sty <- if (mn$bold[i])
    createStyle(textDecoration="bold",fontName="Arial",fontSize=10,wrapText=TRUE)
  else
    createStyle(fontName="Arial",fontSize=10,wrapText=TRUE)
  addStyle(wb,"Methods",sty,rows=i,cols=1)
}
setColWidths(wb,"Methods",cols=1,widths=90)

saveWorkbook(wb,"Results/DrugResistance_SingleMutations.xlsx",overwrite=TRUE)
message("Saved: Results/DrugResistance_SingleMutations.xlsx")
message("Done.")
