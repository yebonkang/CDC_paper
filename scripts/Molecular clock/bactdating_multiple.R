#!/usr/bin/env Rscript
rm(list=ls())
suppressPackageStartupMessages({
  library(BactDating)
  library(ape)
  library(dplyr)
  library(coda)
})

####Settings that have to be set outside this script #####
input <- c("tree_path", "meta_path", "out_dir", "prefix", "nbIts", "thin","reference_name",
           "strains_file")
vals     <- Sys.getenv(input) 
missing  <- input[!nzchar(vals)]
if (length(missing)) {
  stop("These variables have to be set: ", paste(missing, collapse = ", "))
}
tree_path <- vals[["tree_path"]]
meta_path <- vals[["meta_path"]]
out_dir   <- vals[["out_dir"]]
prefix    <- vals[["prefix"]]
nbIts     <- as.integer(vals[["nbIts"]])
thin      <- as.integer(vals[["thin"]])
reference_name <- vals[["reference_name"]]

#####DEFAULTS##########
burnin     <- 0.25
seed       <- 111
updateRoot <- FALSE   # root already set by initRoot()

######Models to test#######
models <- c(
  "strictgamma", #NULL
  "relaxedgamma",  
  "mixedgamma",    
  "arc",  #discrete model 
  "carc",          
  "mixedcarc"      
)

# Only these can be put in one DIC table together
models_continuous <- setdiff(models, c("arc"))

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

####Load the files #####
#Tree
tree <- loadCFML(prefix = tree_path)
tree$tip.label[tree$tip.label == "Reference"] <- reference_name

#strains belonging to the selected phylogroup
strains <- scan(Sys.getenv("strains_file"), what = character(), quiet = TRUE)
strains <- intersect(strains, tree$tip.label)

#prune the tree
tree <- BactDating::drop.tip.useRec(
  tree,
  setdiff(tree$tip.label, strains)
)

#date info
metadata <- read.table(meta_path, sep="\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
colnames(metadata)<-c("Strain", "Year")
metadata$Year[metadata$Year %in% c("ND", "", "Unknown")] <- NA

date_df<-data.frame(Strain=tree$tip.label) |>
  mutate(Year=metadata$Year[match(Strain, metadata$Strain)])

dates <- suppressWarnings(as.integer(date_df$Year))
names(dates)<-date_df$Strain

####root the tree #####
set.seed(seed)
if (is.rooted(tree)) {
  t_rooted <- tree
} else {
  t_rooted <- initRoot(tree, dates, useRec = TRUE)
}
print(t_rooted)
stopifnot(is.rooted(t_rooted))
stopifnot(length(t_rooted$unrec) == nrow(t_rooted$edge))

#check temporal signal 
set.seed(seed)
pdf(file.path(out_dir, paste0(prefix, "_roottotip.pdf")), width = 8, height = 5)
invisible(roottotip(t_rooted, dates, permTest = 10000)) #only save it as PDF
dev.off()


####Fit each model and save everything #####
for (m in models) {
  tryCatch({

    cat("\nFitting model:", m, "\n")
    set.seed(seed)#same seed for every model so they start from the same place

    res_date <- bactdate(
      tree = t_rooted,
      date = dates,
      model = m,
      useRec = TRUE,
      updateRoot = updateRoot,
      nbIts = nbIts,
      thin = thin,
      showProgress = TRUE
    )

    tag <- file.path(out_dir, paste0(prefix, "_", m))

    #save the entire result (read back with readRDS() in the separate script)
    saveRDS(res_date, file = paste0(tag, ".rds"))
    write.tree(res_date$tree, file = paste0(tag, "_dated.tree"))

    #Save MCMC posterior
    mc <- as.mcmc.resBactDating(res_date, burnin = burnin)

    #save the tracer plot, with the model in the title
    pdf(paste0(tag, "_trace.pdf"), width = 14, height = 8)
    par(oma = c(0, 0, 3, 0))
    plot(res_date, "trace", cex = 0.5)
    mtext(paste0("BactDating model: ", m),
          outer = TRUE, line = 0.5, cex = 1.3, font = 2)
    dev.off()

    #save the dated tree plot, with the model in the title
    pdf(paste0(tag, "_tree.pdf"), width = 20, height = 10)
    plot(res_date, "treeCI", cex = 0.5)
    title(main = paste0("BactDating model: ", m))
    dev.off()

    # Extract posterior samples of the MRCA
    root_dates <- tail(
      res_date$record[, Ntip(res_date$tree) + 1],
      nrow(mc)
    )
    stopifnot(length(root_dates) == nrow(mc))

    #combine posterior with MRCA
    mc_all <- as.mcmc(cbind(
      as.matrix(mc),
      MRCA = root_dates
    ))

    write.csv(as.data.frame(mc_all), paste0(tag, "_posterior.csv"), row.names = FALSE)

    #save the dated tree plot, with the model in the title
    pdf(paste0(tag, "_MRCA_trace.pdf"), width = 10, height = 5)
    plot(as.mcmc(root_dates), trace=TRUE,density=TRUE)
    title(main = paste0("BactDating model: ", m))
    dev.off()

    # Calculate credible interval, HPD and ESS
    root_ci <- quantile(root_dates, c(0.025, 0.975))
    ess <- effectiveSize(mc_all)
    hpd <- HPDinterval(mc_all, prob = 0.95)

    writeLines(
      c(paste0("model: ", m),
        paste0("nbIts: ", nbIts, "  thin: ", thin,
               "  burnin: ", burnin, "  seed: ", seed),
        paste0("DIC: ", signif(res_date$dic, 8)),
        paste0("root date (posterior mean): ", signif(mean(root_dates), 8)),
        paste0("root position probability: ", signif(res_date$rootprob, 4)),
        if (!is.null(res_date$pstrict))
          paste0("pstrict (posterior prob. of a strict clock): ",
                 signif(res_date$pstrict, 4)) else NULL,
        "",
        "--- root node 95% CI ---",
        capture.output(print(root_ci)),
        "",
        "--- posterior summary ---",
        capture.output(summary(mc_all)),
        "",
        "--- effective sample size ---",
        capture.output(print(ess)),
        "",
        "--- 95% HPD ---",
        capture.output(print(hpd))),
    con=paste0(tag, "_summary.txt"))

    cat("Effective sample size (ESS):\n"); print(ess)
    if (any(ess < 200, na.rm = TRUE)) {
      cat("WARNING [", m, "]: ESS below 200 for: ",
          paste(names(ess)[ess < 200], collapse = ", "), "\n", sep = "")
    }

  }, error = function(e) message("FAILED on '", m, "': ", conditionMessage(e)))

  graphics.off()
}

####Compare models #####
rds <- setNames(file.path(out_dir, paste0(prefix, "_", models_continuous, ".rds")),
                models_continuous)
rds <- rds[file.exists(rds)]

tab <- data.frame(
  model = names(rds),
  dic   = vapply(rds, function(f) readRDS(f)$dic, numeric(1))
)
tab      <- tab[order(tab$dic), ]
tab$dDIC <- tab$dic - min(tab$dic)

print(tab, row.names = FALSE)
write.csv(tab, file.path(out_dir, paste0(prefix, "_modelcompare.csv")),
          row.names = FALSE)
capture.output(print(tab, row.names = FALSE),file = file.path(out_dir, paste0(prefix, "_modelcompare.txt")))


