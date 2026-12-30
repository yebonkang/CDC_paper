rm(list=ls())
library(readxl)
library(tidyr)
library(cols4all)

read_aln <- function(f) {                    
  items  <- readLines(f)
  h  <- grepl("^>", items)
  headers <- sub("^>", "", items[h])
  seq <- tapply(toupper(items[!h]), cumsum(h)[!h], paste, collapse = "")
  m  <- do.call(rbind, strsplit(seq, ""))
  rownames(m) <- headers
  m
}

LINEAGE=c("Gulf Coast FL group","O141 Gulf Coast 1","O141 Gulf Coast 2")
LINEAGE_COL   <- c(basal = "#8C8C8C", FL = "#f6816eff", GC1 = "#77aaddff", GC2 = "#0f07adff")

#Load metadata
strains <- read_excel("Supplementary data/Supplementary Tables.xlsx",sheet="S7. Gulf Coast tree")|> 
  select(Strain_ID,Serogroup,Phylogroup)
strains<-strains |> 
  mutate(Phylogroup = case_when(
    Phylogroup %in% LINEAGE ~ Phylogroup,
    TRUE ~ "Ancestral"
  ))
table(strains$Phylogroup,useNA="always")

#######Strain order as the tree#######
ord <- list(
  O75 = c("2020V-1054","571-88","3541_04","CFSAVC_051","CP1114","CP1115","CP1111",
          "2011V_1043","CP1112","CP1113","CP1117","CP1116","CP1110"),
  O141 = c("3568_07","PNUSAV000219","VC48","3566_06","3566_08","PNUSAV004952",
           "IRLE0081","PNUSAV000801","2019V-1237","CFSAVC_056","CFSAVC_057",
           "PNUSAV003032","PNUSAV004941","PNUSAV003128","PNUSAV003266","PNUSAV003427",
           "2022V-1152","PNUSAV000815","3528_08","2016V-1085","PNUSAV004646",
           "PNUSAV005631","PNUSAV002912","PNUSAV002902","PNUSAV005530","PNUSAV006389",
           "PNUSAV003844"))
cla <- list(O75  = c(rep("basal", 3), rep("FL", 10)),
            O141 = c(rep("basal", 1),rep("FL", 2), rep("GC1", 3), rep("GC2", 21)))

# Reference
ref <- c(O75 = "3541_04", O141 = "3566_06")
qry <- list(
  O75  = data.frame(s = c("2020V-1054","2011V_1043","CP1114"),
                    lab = c("2020V-1054 (Basal)","2011V_1043 (Gulf Coast FL)","CP1114 (Gulf Coast FL)"),
                    col = c("#8C8C8C","black","#ff7f0eff"),
                    lty = c(1, 2,1), lwd = c(2.5, 1.5,1.5)),
  O141 = data.frame(s = c("3568_07","VC48","3566_06","PNUSAV005530"),
                    lab = c("3568_07 (Basal)","VC48 (Gulf Coast FL)","3566_06(O141 Gulf Coast 1)",
                      "PNUSAV005530 (Gulf Coast 2)"),
                    col = c("#8C8C8C","#ff7f0eff","#1f77b4ff","#52bca3ff"),
                    lty = c(1, 2, 1,2), lwd = c(1.5, 1.5, 1.5,1.5)))
ref <- c(O75 = "CP1114", O141 = "3566_06")
qry <- list(
  O75  = data.frame(s = c("2011V_1043","CP1115","3541_04","2020V-1054"),
                    lab = c("2011V_1043 (Gulf Coast FL)","CP1115 (Gulf Coast FL)","3541_04 (Basal)","2020V-1054 (Basal)"),
                    col = c("#1f77b4ff","#ff7f0eff","#8C8C8C","black"),
                    lty = c(1, 2, 1,2), lwd = c(2.5, 1.5, 1.5,1.5)),
  O141 = data.frame(s = c("3568_07","VC48","3566_06","PNUSAV005530"),
                    lab = c("3568_07 (Basal)","VC48 (Gulf Coast FL)","3566_06(O141 Gulf Coast 1)",
                            "PNUSAV005530 (Gulf Coast 2)"),
                    col = c("#8C8C8C","#ff7f0eff","#1f77b4ff","#52bca3ff"),
                    lty = c(1, 2, 1,2), lwd = c(1.5, 1.5, 1.5,1.5)))
KEY   <- list(O75  = c(basal = "Basal group", FL = "Gulf Coast FL group"),
              O141 = c(basal = "Basal group", FL = "Gulf Coast FL group", GC1 = "O141 Gulf Coast 1",
                       GC2 = "O141 Gulf Coast 2"))




aln  <- c(O75 = "data/O75_aligned.fasta", O141 = "data/O141_aligned.fasta")
mat<-c(O75="data/O75_snp_distance_ATGC.csv", O141="data/O141_snp_distance_ATGC.csv")
out  <- c(O75 = "O75_OAGC_comparison.pdf", O141 = "O141_OAGC_comparison.pdf")
ymax <- c(O75 = 78, O141 = 3)
pal <- c4a("brewer.yl_gn_bu", n = 100)




for (g in c("O75", "O141")) {
  m  <- read_aln(aln[g])
  rownames(m) <- sub("^O[0-9]+_", "", rownames(m))
  rownames(m)[!rownames(m)%in%ord[[g]]]
  ord[[g]][!ord[[g]]%in%rownames(m)]
  m  <- m[ord[[g]], ]
  n  <- nrow(m)
  ok <- matrix(m %in% c("A", "C", "G", "T"), n) # Any ambiguous bases?
  
  # # #read SNP matrix
  # D <- read.csv(mat[g], row.names = 1) |>
  #   as.matrix()
  # rownames(D) <- sub("^O[0-9]+_", "", rownames(D))
  # colnames(D)<- sub("^O[0-9]+_", "", rownames(D))
  # D<-D[ord[[g]],ord[[g]]]
  # #colnames(D)[!colnames(D)%in%rownames(m)]

  s <- m[, colSums(ok) == n]
  D <- matrix(0, n, n, dimnames = list(ord[[g]], ord[[g]]))
  for (i in 1:n) for (j in 1:n) D[i, j] <- sum(s[i, ] != s[j, ])
  cat(g, ": ", ncol(D), " strains, SNP range ", min(D), "-", max(D), "\n", sep = "")

  pdf(out[g], width = 7, height = 10)
  layout(matrix(1:3), heights = c(3, 0.5, 2))   # heatmap, colour bar, panel b

  ## panel a ---------------------------------------------------------------
  par(mar = c(5, 7, 6, 1.5), xpd = NA)
  z <- t(log10(pmax(D, 0.5)))[1:n, n:1]
  image(1:n, 1:n, z, col = pal, zlim = log10(c(0.5, 6000)),
        axes = FALSE, xlab = "", ylab = "")
  axis(1, 1:n, ord[[g]], las = 2, tick = FALSE, line = -0.7, cex.axis = 0.9)
  axis(2, 1:n, rev(ord[[g]]), las = 1, tick = FALSE, line = -0.7, cex.axis = 0.9)
  for (i in 1:n) for (j in 1:n)
    text(j, n + 1 - i, if (D[i, j] >= 1000) sprintf("%.1fk", D[i, j] / 1000) else D[i, j],
         cex = 1, col = if (D[i, j] > 700) "white" else "grey15")
  gap <- max(strwidth(ord[[g]], cex = 0.6))    # clade strip, just left of the longest label
  rect(0.5 - gap - 0.06 * n - 0.5, n:1 - 0.5, 0.5 - gap - 0.3, n:1 + 0.5,
       col = LINEAGE_COL[cla[[g]]], border = NA)
  legend("top", legend = KEY[[g]], fill = LINEAGE_COL[names(KEY[[g]])],
         border = NA, bty = "n", horiz = TRUE, cex = 1.2, inset = c(0, -0.1))
  
  par(mar = c(2.2, 15, 0.4, 1.5), xpd = FALSE)
  nb <- length(pal)
  br <- seq(log10(0.5), log10(6000), length.out = nb + 1)      
  image(br, c(0, 1), matrix(seq_len(nb), nb, 1), col = pal,
        axes = FALSE, xlab = "", ylab = "")
  axis(1, at = log10(c(1, 10, 100, 1000,4000)), labels = c("1", "10", "100", "1,000","4,000"),
       cex.axis = 1)
  axis(1, at = log10(0.5), labels = "0", cex.axis = 1)
  mtext("SNP distance (bp)", 1, 1.9, cex = 0.7)

  ## panel b ---------------------------------------------------------------
  par(mar = c(4, 7.5, 4.4, 2), xpd = NA)
  k  <- ok[match(ref[g], ord[[g]]), ]          
  w  <- (seq_len(sum(k)) - 1) %/% 500           # 500 bp windows
  xs <- tapply(seq_len(sum(k)), w, mean) / 1000
  q  <- qry[[g]]
  ylim_vect<-ifelse(g == "O75",c(0,80),c(0,10))
  plot(NA, xlim = range(xs), ylim = ylim_vect, las = 1, cex.axis = 0.7,
       xlab = "", ylab = "")
  for (r in seq_len(nrow(q))) {
    v   <- ok[match(q$s[r], ord[[g]]), ][k]    
    dd  <- (m[ref[g], k] != m[q$s[r], k]) & v
    den <- tapply(v, w, sum)
    y   <- 100 * tapply(dd, w, sum) / den
    y[den < 50] <- NA                           # drop windows with too few usable sites
    lines(xs, y, col = q$col[r], lty = q$lty[r], lwd = q$lwd[r])
  }
  mtext("Position of the O-antigen cluster (kb)", 1, 2.4, cex = 0.7)
  mtext("Mismatch per500 bp window (%)", 2, 2.6, cex = 0.7)
  mtext(sprintf("Divergence against reference %s", ref[g]),
        3, 1.0, adj = 0, cex = 0.8)
  legend("top", inset = c(0, -0.01), q$lab, col = q$col, lty = q$lty, lwd = q$lwd,
         bty = "n", ncol = 2, cex = 1, seg.len = 2.6)
  
  

  dev.off()
}
