# Run from repository root; write notation keys only into ignored local data.
keys <- character()
for (panel in c('CM','ARM')) {
 disease <- if (panel=='CM') 'cardiomyopathy' else 'arrhythmia'
 e <- new.env(); load(sprintf('data_and_results/datasets/cardioboost/public_dataset/raw_public_cardioBoost_repo/data/%s/train_scaled.RData',disease),envir=e)
 tr <- e$train_scaled
 norm <- function(x) sub('^[^:]*:','',as.character(x))
 keys <- c(keys,paste(panel,tr$gene,norm(tr$HGVSc),norm(tr$HGVSp),sep='|'))
}
folder <- 'data_and_results/alphagenome branch/data/issue_01'
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
writeLines(sort(unique(keys)),file.path(folder,'cardioboost_training_keys.txt'))
cat('Released CardioBoost training keys extracted locally:',length(unique(keys)),'\n')
