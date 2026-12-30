rm(list=ls())
library(ape)
library(readxl)

tree <- read.tree("clonalframe/gulfcoast.labelled_tree.newick")
metadata <- read_excel("Supplementary data/Supplementary Tables.xlsx",sheet="S7. Gulf Coast tree")

all(tree$tip.label %in% metadata$Strain_ID)
setdiff(tree$tip.label, metadata$Strain_ID)
tree$tip.label[tree$tip.label=="Reference"]<-"3528_08"

#date info
date_table <- data.frame(
  Strain = tree$tip.label,
  Year = metadata$Year[
    match(tree$tip.label,metadata$Strain_ID)
  ]
)

date_table[date_table$Year=="ND", ] # check missing data

###prune the tree with missing date
tip_drop=date_table[date_table$Year=="ND", ]$Strain
tree=drop.tip(tree,tip_drop)
date_table<-date_table[date_table$Year!="ND", ]#remove missing data

#rooted?
is.rooted(tree)
#check the root
root_node <- Ntip(tree) + 1
child_nodes <- tree$edge[tree$edge[, 1] == root_node, 2]
basal_clades <- lapply(child_nodes, function(node) {
  if (node <= Ntip(tree)) {
    tree$tip.label[node] # Single tip outgroup
  } else {
    extract.clade(tree, node)$tip.label # Multi-tip outgroup clade
  }
})
basal_clades


if (!dir.exists("./tempEst")){
  dir.create("./tempEst")
}
# Export known dates
write.table(
  date_table,
  "./tempEst/sampling_dates.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.tree(
  tree,
  "./tempEst/clonalGulfCoast_pruned.tree"
)


#Prune individual group
group_list=c(
      "Gulf Coast FL group",
      "O141 Gulf Coast 1",
      "O141 Gulf Coast 2"
    )

group_list%in% unique(metadata$Phylogroup)

for (group in group_list){
  group=as.character(group)
  target= metadata$Strain_ID[which(metadata$Phylogroup == group)]
  target=target[target%in%tree$tip.label] #remove those that are already removed
  tree_name=paste0("pruned_",group)
  tree_pruned=keep.tip(tree,target)
  write.tree(tree_pruned,paste0("./tempEst/",tree_name,".newick"))
}


### tree diagnostic#####
library(dplyr)
dist <- node.depth.edgelength(tree)

df <- data.frame(
  Strain_ID = tree$tip.label,
  Distance = dist[seq_len(Ntip(tree))]
) |>
  left_join(select(metadata,Strain_ID,Year,Phylogroup),by="Strain_ID") |>  
  mutate(Year = as.numeric(Year)) |>
  filter(
    !is.na(Year),
    Phylogroup %in% c(
      "Gulf Coast FL group",
      "O141 Gulf Coast 1",
      "O141 Gulf Coast 2"
    )
  )


# Original pooled regression
m1 <- lm(Distance ~ Year, data = df)
summary(m1)

# Account for different phylogroup intercepts
m2 <- lm(Distance ~ Year + Phylogroup, data = df)
summary(m2)

# Allow different slopes among phylogroups
m3 <- lm(Distance ~ Year * Phylogroup, data = df)
summary(m3)
