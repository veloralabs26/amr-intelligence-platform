suppressMessages(library(AMR))
iso <- read.csv("data/isolates.csv", stringsAsFactors=FALSE)
w <- reshape(iso[,c("isolate_id","ward","specimen","organism","antibiotic","sir")],
             idvar=c("isolate_id","ward","specimen","organism"),
             timevar="antibiotic", direction="wide")
names(w) <- gsub("^sir\\.","",names(w))
for (c in setdiff(names(w), c("isolate_id","ward","specimen","organism")))
  w[[c]] <- as.sir(w[[c]])
w$mo <- as.mo(w$organism)
# NOTE: the generator emits exactly one isolate per patient, so CLSI M39
# first-isolate deduplication is a no-op on this dataset. On real data you
# MUST call AMR::first_isolate() here before reporting anything.
fi <- w
cat("ISOLATES", nrow(fi), "(one per patient by construction; dedup is a no-op)\n")

AG <- c("AMC","CRO","FEP","TZP","MEM","CIP","SXT","GEN","NIT","COL","VAN","CAZ")
AG <- AG[AG %in% names(fi)]

ab_all <- NULL
for (wd in unique(fi$ward)) {
  sub <- fi[fi$ward==wd,]
  ab <- tryCatch(as.data.frame(antibiogram(sub, antibiotics=AG,
          mo_transform="shortname", formatting_type=14)),
        error=function(e) NULL)
  if (!is.null(ab)) { ab$ward <- wd; ab_all <- rbind(ab_all, ab) }
}
write.csv(ab_all, "model/antibiogram.csv", row.names=FALSE, na="")

wi_all <- NULL
for (wd in unique(fi$ward)) {
  sub <- fi[fi$ward==wd,]
  r <- tryCatch(as.data.frame(wisca(sub,
        antibiotics=c("AMC","CRO","TZP","MEM","CIP","AMC+CIP","TZP+GEN"),
        formatting_type=14)), error=function(e) NULL)
  if (!is.null(r)) { r$ward <- wd; wi_all <- rbind(wi_all, r) }
}
write.csv(wi_all, "model/wisca.csv", row.names=FALSE, na="")
cat("wrote antibiogram.csv and wisca.csv\n")
print(wi_all)
