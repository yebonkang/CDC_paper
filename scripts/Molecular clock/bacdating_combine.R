rm(list=ls())
library(BactDating)
library(ape)
library(coda)
library(dplyr)
library(readxl)

res1 <- readRDS("BactDating_results/GC2_strictgamma.rds")
res2 <- readRDS("BactDating_results/GC2_seed222_strictgamma.rds")
res3 <- readRDS("BactDating_results/GC2_seed333_strictgamma.rds")

results <- list(
  Run1 = res1,
  Run2 = res2,
  Run3 = res3
)

burnin <- 0.25

#### Extract posterior samples 
extract_posterior <- function(res) {
  
  record <- res$record
  
  # Remove burn-in
  post <- record[
    (floor(nrow(record) * burnin) + 1):nrow(record),
    , drop = FALSE
  ]
  
  # Extract parameters
  df <- data.frame(
    mu = post[, "mu"],
    sigma = post[, "sigma"],
    alpha = post[, "alpha"],
    TMRCA = post[, Ntip(res$tree) + 1],
    likelihood = post[, "likelihood"]
  )
  
  # Remove fixed sigma for strict clock
  if (res$model == "strictgamma") {
    df$sigma <- NULL
  }
  
  return(df)
}

posterior_list <- lapply(results, extract_posterior)

###Assess convergence ###########
mc1 <- as.mcmc(posterior_list[[1]])
mc2 <- as.mcmc(posterior_list[[2]])
mc3 <- as.mcmc(posterior_list[[3]])
chains <- mcmc.list(mc1, mc2, mc3)
length(chains)

# ESS for each individual chain
lapply(chains, effectiveSize)


# Combined ESS
effectiveSize(chains)

# Trace plots and posterior densities
plot(chains)

# Gelman-Rubin convergence diagnostic######3
gelman.diag(chains, autoburnin = FALSE,
            multivariate = FALSE)

#### combine chains#####
combined <- bind_rows(posterior_list)
combined |> 
  summarise(across(everything(), mean))
combined |> 
  summarise(across(everything(), median))

hpd <- HPDinterval(as.mcmc(combined), prob = 0.95)

summary_tbl <- data.frame(
  Parameter = colnames(combined),
  Mean = colMeans(combined),
  Median = apply(combined, 2, median),
  HPD_lower = hpd[, 1],
  HPD_upper = hpd[, 2],
  ESS = effectiveSize(chains),
  row.names = NULL
)

print(summary_tbl)

##### Save results #####
write.csv(combined,
          "BactDating_results/GC2_combined_posterior.csv",
          row.names = FALSE)

write.csv(summary_tbl,
          "BactDating_results/GC2_combined_summary.csv",
          row.names = FALSE)

saveRDS(chains,
        "BactDating_results/GC2_combined_chains.rds")

# Extract only TMRCA from each chain
mrca_chains <- chains[, "TMRCA", drop = FALSE]
# Save trace and density plots
pdf("BactDating_results/GC2_combined_MRCA_trace.pdf",width = 10, height = 5)
plot(mrca_chains,trace = TRUE,density = TRUE)
dev.off()

# Construct combined dated tree
# Use the first run as the topology template
tree <- res1$tree
n_nodes <- Ntip(tree) + Nnode(tree)
root_node <- Ntip(tree) + 1

# Extract posterior node dates from each chain
node_dates_list <- lapply(results, function(res) {
  record <- res$record
  record[
    (floor(nrow(record) * burnin) + 1):nrow(record),
    seq_len(n_nodes),
    drop = FALSE
  ]
})

# Combine posterior node dates
node_dates <- do.call(rbind, node_dates_list)

# Posterior mean dates
mean_dates <- colMeans(node_dates)

# Calculate branch lengths in years
tree$edge.length <- mean_dates[tree$edge[, 2]] -
  mean_dates[tree$edge[, 1]]

tree$root.time <- unname(mean_dates[root_node])
tree$subs <- NULL

node_hpd <- HPDinterval(
  as.mcmc(node_dates),
  prob = 0.95
)

# Create combined object for plotting
res_combined <- structure(
  list(
    tree = tree,
    rootdate = tree$root.time,
    CI = node_hpd
  ),
  class = "resBactDating"
)


# Save combined dated tree figure
root_year=res_combined$tree$root.time
grid_years <- seq(1970, 2020, by = 10)

#i want to relabel the tips as well!
meta_path="Supplementary data/Supplementary Tables.xlsx"
metadata <- read_excel(meta_path,sheet="S7. Gulf Coast tree")
setdiff(res_combined$tree$tip.label, metadata$Strain_ID)#nope!
setdiff(metadata$Strain_ID,res_combined$tree$tip.label)

idx=match(res_combined$tree$tip.label,metadata$Strain_ID)
res_combined$tree$tip.label
gsub(")*","",metadata$Label[idx])
lab <- gsub("\\s+", " ", metadata$Label[idx])      
res_combined$tree$tip.label<- lab


pdf("BactDating_results/GC2_combined_tree.pdf",width = 10, height = 6)
par(mar = c(4, 1, 1, 0.1), cex.axis = 0.7)
plot(res_combined$tree,
     cex = 0.7,
     x.lim = c(1960, 2045) - root_year,
     font=1)
#plot(res_combined, "treeCI", cex = 0.5)
abline(v = grid_years  - root_year, col = adjustcolor("grey70", 0.6), lwd = 0.6)
lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
yy <- lp$yy[seq_len(nrow(res_combined$CI))]
is_tip<-seq_len(nrow(res_combined$CI)) <= Ntip(res_combined$tree)
red    <- is_tip & res_combined$CI[, 1] != res_combined$CI[, 2]       # tips with a date range
segments(res_combined$CI[, 1]-root_year, yy, res_combined$CI[, 2]-root_year, yy, lend = 1, lwd = 4,
         col = ifelse(red, adjustcolor(NA),
                      adjustcolor("skyblue3", 0.6)))
axisPhylo(root.time = root_year, backward = FALSE)
mtext("Year", side = 1, line = 2.5,cex=0.8)
dev.off()


pdf("BactDating_results/GC2_combined_tree_v1.pdf",width = 10, height = 6)
par(mar = c(4, 1, 1, 5), cex.axis = 0.7)
plot(res_combined,"treeCI", cex = 0.5)
mtext("Year", side = 1, line = 2.5,cex=0.8)
dev.off()

### Density plot for TMRCA####
tmrca <- combined$TMRCA
den <- density(tmrca, adjust = 1.5)
med <- median(tmrca)
ci <- hpd["TMRCA", ]

pdf("BactDating_results/GC2_combined_TMRCA_density.pdf",
    width = 5, height = 4)

par(mar = c(4, 4, 1, 1), cex.axis = 0.8)

plot(den,
     main = "",
     sub = "",
     xlab = "Year",
     ylab = "Density",
     lwd = 1)

# Shade 95% HPD interval
idx <- den$x >= ci[1] & den$x <= ci[2]

polygon(
  c(den$x[idx], rev(den$x[idx])),
  c(den$y[idx], rep(0, sum(idx))),
  col = adjustcolor("skyblue3", alpha.f = 0.4),
  border = NA
)

# Posterior median
abline(v = med, lty = 2, lwd = 1.5)

dev.off()
