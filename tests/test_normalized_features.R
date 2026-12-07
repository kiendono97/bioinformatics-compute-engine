source("R/normalized_features.R")
a <- data.frame(Chromosome=c("1","1","2","2"),Start=1:4,Stop=11:14,Strand="+",
                `Gene Symbol`=c("DUP","DUP","LEFT",NA),gene_name=c("DUP","DUP","RIGHT","FALLBACK"),check.names=FALSE)
for (s in c(paste0("CTLi-",1:3),paste0("ZNF750i-",1:3))) a[[s]] <- seq_len(nrow(a))
p <- parse_normalized_features(a)
stopifnot(nrow(p$x)==4,!anyDuplicated(rownames(p$x)),
          all(p$annotation$mapping_status[1:2]=="duplicate_symbol_retained"),
          is.na(p$annotation$symbol[3]),p$annotation$symbol[4]=="FALLBACK")
# Explicit column selection must survive reordering, while expression remains unchanged.
q <- parse_normalized_features(a[,rev(seq_len(ncol(a)))])
stopifnot(identical(p$x,q$x))
bad <- a;bad$`CTLi-1`[1] <- NA_real_
stopifnot(inherits(try(parse_normalized_features(bad),silent=TRUE),"try-error"))
bad <- a;bad$gene_name <- NULL
stopifnot(inherits(try(parse_normalized_features(bad),silent=TRUE),"try-error"))
cat("PASS: named columns; duplicate retention; symbol conflict; fallback; missing numeric/annotation rejection\n")
