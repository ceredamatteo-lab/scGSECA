#jenks function for adaptive cut of results
#uso la funzione jenks partendo dal risultato completo di scGSECA (slot 'gseca'), esplicito il ranking con la colonna combination e calcolo la cumulata di AS

library(BAMMtools)

find.jenks = function(x){
  d=getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point = subset(x, -log10(x$cumulative) <= d)[1, 'combination']
  return(point)}

#res result from a single comparison 
# comparison = 1
# 
# res <- unique(res[[comparison]]$gseca[,c("gene_set","AS")]) 
# res <- res[order(res$AS),]
# res$combination=1:nrow(res)
# res$AS2 <- res$AS+0.0000000001
# res$cumulative = cumsum(res$AS2)
# 
# relevant_results = find.jenks(res)
# res <- res[1:as.integer(relevant_results),]
