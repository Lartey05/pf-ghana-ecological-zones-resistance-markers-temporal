# =============================================================================
# Haplotype Analysis — Carrier Frequencies, Barplots, Excel
# Monoclonal infections only (s_COI == 1)
# Grouping: Year x Ecology (Transmission collapsed)
# =============================================================================

# ── 0. Packages ───────────────────────────────────────────────────────────────
for (pkg in c("tidyverse","openxlsx","scales","readxl")) {
  if (!requireNamespace(pkg,quietly=TRUE)) install.packages(pkg)
}
library(tidyverse); library(openxlsx); library(scales); library(readxl)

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

YEAR_COLORS <- c("2018"="#1f77b4","2023"="#d62728")
if (!dir.exists("Results"))             dir.create("Results")
if (!dir.exists("Results/Haplotypes")) dir.create("Results/Haplotypes")

# Monoclonal samples only
mono <- df %>% filter(s_COI==1)
message("Monoclonal samples: ",n_distinct(mono$s_Sample))

# ── 2. Helper functions ───────────────────────────────────────────────────────
parse_aa <- function(s) {
  if (is.na(s)||s=="Unmappable") return(NULL)
  tryCatch({
    part <- sub(".*--","",s); tok <- strsplit(part,":")[[1]]
    setNames(substr(tok,nchar(tok),nchar(tok)),
             substr(tok,1,nchar(tok)-1))
  }, error=function(e) NULL)
}
get_aa <- function(rows,pos) {
  for (i in seq_len(nrow(rows))) {
    p <- parse_aa(rows$h_AATyped[i])
    if (!is.null(p) && as.character(pos)%in%names(p))
      return(p[as.character(pos)])
  }
  NA_character_
}
wilson_ci <- function(k,n,z=1.96) {
  if (is.na(n)||n==0) return(c(lower=NA_real_,upper=NA_real_))
  p<-k/n; d<-1+z^2/n
  ctr<-(p+z^2/(2*n))/d; mg<-z*sqrt(p*(1-p)/n+z^2/(4*n^2))/d
  c(lower=max(0,ctr-mg),upper=min(1,ctr+mg))
}

# ── 3. Haplotype definitions ──────────────────────────────────────────────────
PFCRT_HAPS  <- tribble(~Haplotype,~Class,~N_muts,
  "CVMNK","Wildtype",0L,"CVIET","Triple mutant",3L)
PFMDR1_HAPS <- tribble(~Haplotype,~Class,~N_muts,
  "NYD","Wildtype",0L,"NFD","Single mutant",1L,"YFD","Double mutant",2L)
PFDHFR_HAPS <- tribble(~Haplotype,~Class,~N_muts,
  "NCSI","Wildtype",0L,"NRNI","Double mutant",2L,
  "ICNI","Double mutant",2L,"IRNI","Triple mutant",3L)
PFDHPS_HAPS <- tribble(~Haplotype,~Class,~N_muts,
  "ISAKAA","Wildtype",0L,"ISGKAA","Single mutant",1L,
  "ISGEAA","Double mutant",2L,"IAGKAA","Double mutant",2L,
  "IAGKAS","Triple mutant",3L,"VAGKAS","Quadruple mutant",4L)
CROSS_HAPS  <- tribble(~Haplotype,~Class,~N_muts,
  "NCSI_ISAKAA","Wildtype",0L,
  "IRNI_ISAKAA","Triple mutant",3L,
  "NRNI_ISGKAA","Triple mutant",3L,
  "IRNI_ISGKAA","Quadruple mutant",4L,
  "NRNI_IAGKAA","Quadruple mutant",4L,
  "IRNI_ISGEAA","Quintuple mutant",5L,
  "IRNI_IAGKAA","Quintuple mutant",5L,
  "NRNI_IAGKAS","Quintuple mutant",5L,
  "ICNI_IAGKAS","Quintuple mutant",5L,
  "IRNI_IAGKAS","Sextuple mutant",6L,
  "IRNI_VAGKAS","Septuple mutant",7L)

# ── 4. Build haplotype calls per sample ──────────────────────────────────────
message("Building haplotype calls...")
smeta <- df %>% distinct(s_Sample,Year,Ecology)

pfcrt_c<-list(); pfmdr1_c<-list(); pfdhfr_c<-list()
pfdhps_c<-list(); cross_c<-list()

for (i in seq_len(nrow(smeta))) {
  samp <- smeta$s_Sample[i]; yr <- smeta$Year[i]
  eco  <- as.character(smeta$Ecology[i])
  sg   <- mono %>% filter(s_Sample==samp)
  base <- list(s_Sample=samp,Year=yr,Ecology=eco)

  # pfcrt (positions 72,73,74,75,76)
  crt <- sg %>% filter(Amplicon=="pfcrt")
  if (nrow(crt)==1) {
    p <- parse_aa(crt$h_AATyped[1])
    if (!is.null(p)) {
      h <- paste0(p["72"],p["73"],p["74"],p["75"],p["76"])
      if (!grepl("NA",h))
        pfcrt_c[[length(pfcrt_c)+1]] <- c(base,Haplotype=h)
    }
  }
  # pfmdr1 (N86Y, Y184F, D1246Y)
  m86 <- sg%>%filter(Amplicon=="mdr1-86")
  m184<- sg%>%filter(Amplicon=="mdr1-184")
  m1246<-sg%>%filter(Amplicon=="mdr1-1246")
  if (nrow(m86)==1&&nrow(m184)==1&&nrow(m1246)==1) {
    a86<-get_aa(m86,86); a184<-get_aa(m184,184); a1246<-get_aa(m1246,1246)
    if (!any(is.na(c(a86,a184,a1246))))
      pfmdr1_c[[length(pfmdr1_c)+1]] <- c(base,Haplotype=paste0(a86,a184,a1246))
  }
  # pfdhfr (N51I,C59R,S108N,I164L)
  d5159 <- sg%>%filter(Amplicon=="dhfr-51-59")
  d108  <- sg%>%filter(Amplicon=="dhfr-108-164")
  if (nrow(d5159)==1&&nrow(d108)==1) {
    a51<-get_aa(d5159,51); a59<-get_aa(d5159,59)
    a108<-get_aa(d108,108); a164<-get_aa(d108,164)
    if (!any(is.na(c(a51,a59,a108,a164))))
      pfdhfr_c[[length(pfdhfr_c)+1]] <- c(base,Haplotype=paste0(a51,a59,a108,a164))
  }
  # pfdhps (I431V,S436A,A437G,K540E,A581G,A613S)
  d436 <- sg%>%filter(Amplicon=="dhps-436-437")
  d540 <- sg%>%filter(Amplicon=="dhps-540")
  d581 <- sg%>%filter(Amplicon=="dhps-581")
  d613 <- sg%>%filter(Amplicon=="dhps-613")
  if (nrow(d436)==1&&nrow(d540)==1&&nrow(d613)==1) {
    p436 <- parse_aa(d436$h_AATyped[1])
    if (!is.null(p436)) {
      a431<-p436["431"]; a436<-p436["436"]; a437<-p436["437"]
      a540<-get_aa(d540,540)
      a581<-if(nrow(d581)==1) get_aa(d581,581) else "A"
      a613<-get_aa(d613,613)
      if (!any(is.na(c(a431,a436,a437,a540,a581,a613))))
        pfdhps_c[[length(pfdhps_c)+1]] <- c(base,
          Haplotype=paste0(a431,a436,a437,a540,a581,a613))
    }
  }
  # cross-gene DHFR x DHPS
  if (nrow(d5159)==1&&nrow(d108)==1&&nrow(d436)==1&&
      nrow(d540)==1&&nrow(d613)==1) {
    p436x <- parse_aa(d436$h_AATyped[1])
    if (!is.null(p436x)) {
      a51x<-get_aa(d5159,51); a59x<-get_aa(d5159,59)
      a108x<-get_aa(d108,108); a164x<-get_aa(d108,164)
      a431x<-p436x["431"]; a436x<-p436x["436"]; a437x<-p436x["437"]
      a540x<-get_aa(d540,540)
      a581x<-if(nrow(d581)==1) get_aa(d581,581) else "A"
      a613x<-get_aa(d613,613)
      if (!any(is.na(c(a51x,a59x,a108x,a164x,
                        a431x,a436x,a437x,a540x,a581x,a613x))))
        cross_c[[length(cross_c)+1]] <- c(base,
          Haplotype=paste0(a51x,a59x,a108x,a164x,"_",
                           a431x,a436x,a437x,a540x,a581x,a613x))
    }
  }
}

fix_df <- function(lst) {
  if (!length(lst)) return(tibble())
  bind_rows(lst) %>%
    mutate(Ecology=factor(Ecology,levels=c("Coastal","Forest","Guinea savannah")),
           Year=as.integer(Year))
}
pfcrt_df <-fix_df(pfcrt_c);  pfmdr1_df<-fix_df(pfmdr1_c)
pfdhfr_df<-fix_df(pfdhfr_c); pfdhps_df<-fix_df(pfdhps_c)
cross_df <-fix_df(cross_c)
message("  pfcrt:",nrow(pfcrt_df)," pfmdr1:",nrow(pfmdr1_df),
        " pfdhfr:",nrow(pfdhfr_df)," pfdhps:",nrow(pfdhps_df),
        " cross:",nrow(cross_df))

# ── 5. Frequency table per gene ───────────────────────────────────────────────
freq_hap <- function(hap_df, hap_defs, gene_lbl) {
  if (!nrow(hap_df)) return(tibble())
  grid <- expand.grid(
    Year    =c(2018L,2023L),
    Ecology =factor(c("Coastal","Forest","Guinea savannah"),
                    levels=c("Coastal","Forest","Guinea savannah")),
    Haplotype=hap_defs$Haplotype, stringsAsFactors=FALSE)
  cnt <- hap_df %>%
    group_by(Year,Ecology,Haplotype) %>%
    summarise(N_carriers=n(),.groups="drop")
  den <- hap_df %>%
    group_by(Year,Ecology) %>%
    summarise(N_total=n(),.groups="drop")
  grid %>%
    left_join(cnt,by=c("Year","Ecology","Haplotype")) %>%
    left_join(den,by=c("Year","Ecology")) %>%
    mutate(N_carriers=replace_na(N_carriers,0L)) %>%
    left_join(hap_defs,by="Haplotype") %>%
    rowwise() %>%
    mutate(Freq    =if_else(!is.na(N_total)&N_total>0,
                            round(N_carriers/N_total,4),NA_real_),
           CI_Lower=round(wilson_ci(N_carriers,N_total%||%0L)["lower"],4),
           CI_Upper=round(wilson_ci(N_carriers,N_total%||%0L)["upper"],4)) %>%
    ungroup() %>%
    mutate(Gene    =gene_lbl,
           Ecology =factor(Ecology,levels=c("Coastal","Forest","Guinea savannah")),
           Haplotype=factor(Haplotype,levels=hap_defs$Haplotype)) %>%
    arrange(Ecology,Year,N_muts,Haplotype)
}
`%||%` <- function(a,b) if(!is.null(a)) a else b

pfcrt_fr <-freq_hap(pfcrt_df, PFCRT_HAPS,  "pfcrt")
pfmdr1_fr<-freq_hap(pfmdr1_df,PFMDR1_HAPS, "pfmdr1")
pfdhfr_fr<-freq_hap(pfdhfr_df,PFDHFR_HAPS, "pfdhfr")
pfdhps_fr<-freq_hap(pfdhps_df,PFDHPS_HAPS, "pfdhps")
cross_fr <-freq_hap(cross_df, CROSS_HAPS,  "DHFR_DHPS")

# ── 5b. Fisher exact p-values (2018 vs 2023) per Haplotype x Ecology ─────────
# 2x2 table: Year (2018/2023) x Status (carrier/non-carrier)
fisher_pvals <- function(fr) {
  if (!nrow(fr)) return(tibble())
  # Convert factors to character BEFORE pmap — pmap passes factor integer codes
  fr_chr <- fr %>%
    mutate(Haplotype=as.character(Haplotype),
           Ecology  =as.character(Ecology))
  combos <- fr_chr %>% distinct(Haplotype, Ecology)
  purrr::pmap_dfr(combos, function(Haplotype, Ecology) {
    sub <- fr_chr %>%
      filter(Haplotype==!!Haplotype, Ecology==!!Ecology)
    r18 <- sub %>% filter(Year==2018)
    r23 <- sub %>% filter(Year==2023)
    n18 <- if(nrow(r18)>0) r18$N_total[1]    else 0L
    k18 <- if(nrow(r18)>0) r18$N_carriers[1] else 0L
    n23 <- if(nrow(r23)>0) r23$N_total[1]    else 0L
    k23 <- if(nrow(r23)>0) r23$N_carriers[1] else 0L
    if (n18==0 || n23==0)
      return(tibble(Haplotype=Haplotype, Ecology=Ecology,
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
    tibble(Haplotype=Haplotype, Ecology=Ecology,
           P_value=pv, P_label=lbl, sig_star=star)
  })
}

pfcrt_pv  <- fisher_pvals(pfcrt_fr)
pfmdr1_pv <- fisher_pvals(pfmdr1_fr)
pfdhfr_pv <- fisher_pvals(pfdhfr_fr)
pfdhps_pv <- fisher_pvals(pfdhps_fr)
cross_pv  <- fisher_pvals(cross_fr)

# Join p-values back into frequency tables
add_pvals <- function(fr, pv) {
  if (!nrow(fr)||!nrow(pv)) return(fr %>% mutate(P_value=NA_real_,P_label=""))
  fr %>% left_join(pv, by=c("Haplotype","Ecology"))
}
pfcrt_fr  <- add_pvals(pfcrt_fr,  pfcrt_pv)
pfmdr1_fr <- add_pvals(pfmdr1_fr, pfmdr1_pv)
pfdhfr_fr <- add_pvals(pfdhfr_fr, pfdhfr_pv)
pfdhps_fr <- add_pvals(pfdhps_fr, pfdhps_pv)
cross_fr  <- add_pvals(cross_fr,  cross_pv)

# ── 6. Barplots ───────────────────────────────────────────────────────────────
message("Generating barplots...")
bar_thm <- theme_bw(base_size=10)+theme(
  strip.background=element_rect(fill="grey92",colour="grey70"),
  strip.text=element_text(face="bold",size=9,colour="black"),
  plot.title=element_text(face="bold",size=11),
  plot.subtitle=element_text(size=9,colour="grey40"),
  plot.caption=element_text(size=7,colour="grey50"),
  legend.position="top",legend.title=element_text(face="bold"),
  axis.text.x=element_text(size=8,angle=30,hjust=1),
  axis.text.y=element_text(size=8),
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  panel.spacing=unit(0.5,"lines"))

plot_hap <- function(fr, gid, hap_lvls) {
  if (!nrow(fr)) return(invisible(NULL))
  nz <- fr %>% group_by(Haplotype) %>%
    summarise(tot=sum(N_carriers,na.rm=TRUE),.groups="drop") %>%
    filter(tot>0) %>% pull(Haplotype) %>% as.character()
  if (!length(nz)) return(invisible(NULL))
  pdat <- fr %>%
    filter(as.character(Haplotype)%in%nz) %>%
    mutate(Year=factor(Year),
           Haplotype=factor(as.character(Haplotype),
                            levels=hap_lvls[hap_lvls%in%nz]))

  # P-value annotation: one label per Haplotype x Ecology (above tallest bar)
  pann <- pdat %>%
    filter(!is.na(P_value)) %>%
    group_by(Haplotype,Ecology,P_value,P_label) %>%
    summarise(y_pos=max(Freq,na.rm=TRUE)+0.04, .groups="drop") %>%
    distinct(Haplotype,Ecology,P_value,P_label,y_pos) %>%
    mutate(sig_star = case_when(
      is.na(P_value)  ~ "",
      P_value < 0.001 ~ "***",
      P_value < 0.01  ~ "**",
      P_value < 0.05  ~ "*",
      TRUE            ~ "ns"))

  p <- ggplot(pdat,aes(x=Haplotype,y=Freq,fill=Year))+
    geom_col(position=position_dodge(0.72),width=0.65,alpha=0.92)+
    # Significance stars above bars
    geom_text(data=pann %>% filter(sig_star!="ns"&sig_star!=""),
              aes(x=Haplotype,y=y_pos,label=sig_star),
              inherit.aes=FALSE,size=3.5,colour="black",fontface="bold")+
    # P-value text for ns (smaller, grey)
    geom_text(data=pann %>% filter(sig_star=="ns"),
              aes(x=Haplotype,y=y_pos,label=P_label),
              inherit.aes=FALSE,size=2.5,colour="grey50")+
    facet_wrap(~Ecology,nrow=1)+
    scale_fill_manual(values=c("2018"="#1f77b4","2023"="#d62728"))+
    scale_y_continuous(labels=scales::percent_format(accuracy=1),
      limits=c(0,1.15),breaks=c(0,.25,.5,.75,1),
      expand=expansion(mult=c(0,.02)))+
    labs(title=paste0("Haplotype Carrier Frequency — ",gid),
         subtitle="Monoclonal infections | Symptomatic | 2018 vs 2023 | by Ecological Zone",
         x=NULL,y="Frequency",fill="Year",
         caption=paste0("Monoclonal only (s_COI=1). Transmission collapsed.
",
           "Fisher exact test (2018 vs 2023): ***p<0.001, **p<0.01, *p<0.05, ns=not significant."))+
    bar_thm
  fn <- file.path("Results/Haplotypes",paste0("barplot_",gid,".png"))
  nh <- length(nz); w <- max(nh*1.8+3,8)
  ggsave(fn,p,width=w,height=5.5,dpi=180,limitsize=FALSE)
  message("  Saved: ",fn); fn
}

fp_crt  <- plot_hap(pfcrt_fr, "pfcrt",  PFCRT_HAPS$Haplotype)
fp_mdr1 <- plot_hap(pfmdr1_fr,"pfmdr1", PFMDR1_HAPS$Haplotype)
fp_dhfr <- plot_hap(pfdhfr_fr,"pfdhfr", PFDHFR_HAPS$Haplotype)
fp_dhps <- plot_hap(pfdhps_fr,"pfdhps", PFDHPS_HAPS$Haplotype)
fp_cross<- plot_hap(cross_fr, "DHFR_DHPS",CROSS_HAPS$Haplotype)

# ── 7. Excel ──────────────────────────────────────────────────────────────────
message("Writing Excel...")
BH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
CH <- createStyle(textDecoration="bold",halign="center",valign="center",
  borderStyle="thin",fontName="Arial",fontSize=10,wrapText=TRUE)
DE <- createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=9)
DO <- createStyle(halign="center",valign="center",borderStyle="thin",fontName="Arial",fontSize=9)
PE <- createStyle(numFmt="0.00%",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)
PO <- createStyle(numFmt="0.00%",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)
ZS <- createStyle(textDecoration="italic",halign="center",borderStyle="thin",fontName="Arial",fontSize=9)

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
    z <- "N_carriers"%in%names(dat) && !is.na(dat$N_carriers[r]) &&
         dat$N_carriers[r]==0
    s <- if(z) ZS else if(r%%2==0) DE else DO
    sp<- if(z) ZS else if(r%%2==0) PE else PO
    addStyle(wb,sn,s,rows=r+2,cols=1:nc,gridExpand=TRUE)
    if(!is.null(pcols))
      addStyle(wb,sn,sp,rows=r+2,cols=pcols,gridExpand=TRUE)
  }
  freezePane(wb,sn,firstActiveRow=3)
}
add_fig <- function(wb,sn,fp,ttl,w,h) {
  if (is.null(fp)) return(invisible(NULL))
  addWorksheet(wb,sn); nc<-16
  mergeCells(wb,sn,cols=1:nc,rows=1)
  writeData(wb,sn,ttl,startRow=1,startCol=1)
  addStyle(wb,sn,BH,rows=1,cols=1:nc,gridExpand=TRUE)
  setRowHeights(wb,sn,rows=1,heights=22)
  insertImage(wb,sn,fp,startRow=2,startCol=1,width=w,height=h,units="in")
}

write_hap_sheet <- function(wb,sn,fr,ttl) {
  if (!nrow(fr)) return(invisible(NULL))
  dat <- fr %>%
    mutate(across(c(Gene,Haplotype,Class,Ecology),as.character)) %>%
    # Keep one P_value row per Haplotype x Ecology (from 2018 row)
    arrange(Year) %>%
    group_by(Ecology,Gene,Haplotype,Class,N_muts) %>%
    mutate(P_value_2018v2023=first(P_value[!is.na(P_value)])) %>%
    ungroup() %>%
    select(Year,Ecology,Gene,Haplotype,Class,N_muts,N_total,N_carriers,
           Freq,CI_Lower,CI_Upper,P_value_2018v2023)
  pc <- which(names(dat)%in%c("Freq","CI_Lower","CI_Upper"))
  pv_col <- which(names(dat)=="P_value_2018v2023")
  write_tbl(wb,sn,dat,ttl,pcols=pc)
  # Format p-value column
  PV_FMT <- createStyle(numFmt="0.0000",halign="center",
    borderStyle="thin",fontName="Arial",fontSize=9)
  for(r in seq_len(nrow(dat)))
    if(!is.na(dat$P_value_2018v2023[r]))
      addStyle(wb,sn,PV_FMT,rows=r+2,cols=pv_col)
  setColWidths(wb,sn,cols=1:ncol(dat),
    widths=c(7,10,10,16,18,9,9,11,11,11,11,16))
}

wb <- createWorkbook()
write_hap_sheet(wb,"pfcrt_Haplotypes",pfcrt_fr,
  "pfcrt Haplotype Frequency — Monoclonal (Year x Ecology)")
write_hap_sheet(wb,"pfmdr1_Haplotypes",pfmdr1_fr,
  "pfmdr1 Haplotype Frequency — Monoclonal (Year x Ecology)")
write_hap_sheet(wb,"pfdhfr_Haplotypes",pfdhfr_fr,
  "pfdhfr Haplotype Frequency — Monoclonal (Year x Ecology)")
write_hap_sheet(wb,"pfdhps_Haplotypes",pfdhps_fr,
  "pfdhps Haplotype Frequency — Monoclonal (Year x Ecology)")
write_hap_sheet(wb,"DHFR_DHPS_Haplotypes",cross_fr,
  "DHFR+DHPS Combined Haplotype Frequency — Monoclonal (Year x Ecology)")

for (lst in list(
  list("Barplot_pfcrt",  fp_crt,  "pfcrt Haplotype Frequencies",  8,5),
  list("Barplot_pfmdr1", fp_mdr1, "pfmdr1 Haplotype Frequencies", 8,5),
  list("Barplot_pfdhfr", fp_dhfr, "pfdhfr Haplotype Frequencies", 8,5),
  list("Barplot_pfdhps", fp_dhps, "pfdhps Haplotype Frequencies",10,5),
  list("Barplot_DHFR_DHPS",fp_cross,"DHFR+DHPS Haplotype Frequencies",14,5))) {
  add_fig(wb,lst[[1]],lst[[2]],lst[[3]],lst[[4]],lst[[5]])
}

saveWorkbook(wb,"Results/DrugResistance_Haplotypes.xlsx",overwrite=TRUE)
message("Saved: Results/DrugResistance_Haplotypes.xlsx")
message("Done.")
