args <- commandArgs(trailingOnly=TRUE)
load(args[1])
stopifnot(exists("checklists"), is.list(checklists), length(checklists)>=2)
g <- as.data.frame(readRDS(args[2]))
cl <- as.data.frame(checklists[[1]])
s <- as.data.frame(checklists[[2]])
stopifnot(all(c("entity_ID","entity_class") %in% names(cl)),all(c("entity_ID","geology","longitude","latitude","range","age_MA") %in% names(g)),all(c("entity_ID","native") %in% names(s)))
ii <- unique(as.character(cl$entity_ID[cl$entity_class %in% c("Island","Island Part","Island Group")]))
g <- g[as.character(g$entity_ID) %in% ii & tolower(as.character(g$geology)) %in% c("atoll","floor","floor/volcanic","volcanic"),]
s <- s[as.character(s$entity_ID) %in% as.character(g$entity_ID) & !is.na(s$native) & as.character(s$native)=="1",]
if (!"work_species" %in% names(s)) {
  stopifnot(all(c("genus","species_epithet") %in% names(s)))
  s$work_species <- paste(s$genus,s$species_epithet)
}
for (f in c("questionable","quest_native")) {
  if (f %in% names(s)) s <- s[is.na(s[[f]]) | as.character(s[[f]])!="1",] else message("FLAG NOT AVAILABLE: ",f)
}
write.csv(unique(s[,c("entity_ID","work_species")]),args[3],row.names=FALSE,na="")
write.csv(g[,c("entity_ID","geology","longitude","latitude","range","age_MA")],args[4],row.names=FALSE,na="")
cat("Public oceanic entities:",length(unique(g$entity_ID)),"native checklist rows:",nrow(s),"\n")
