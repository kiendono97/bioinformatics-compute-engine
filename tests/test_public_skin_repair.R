Sys.setenv(SKIN_FUNCTIONS_ONLY="1")
source("scripts/public_skin_series.R")
bad <- function(expr) stopifnot(inherits(tryCatch({force(expr);NULL},error=identity),"error"))
p<-parsed_ids(c('"ENSG00000000003.14|TSPAN6"','ENSG00000000419.12|DPM1'))
stopifnot(identical(p$key,c("ENSG00000000003","ENSG00000000419")),identical(p$supplied_symbol,c("TSPAN6","DPM1")))
md<-data.frame(geo_accession=c("GSM1","GSM2"),title=c("Healthy, 1","Psoriasis, 1"),description=c("1-UH-AAligned.sortedByCoord.out.bam","2-UH-BAligned.sortedByCoord.out.bam"),row.names=c("GSM1","GSM2"))
stopifnot(identical(sample_bijection(c("UH-BAligned.sortedByCoord.out.bam","UH-AAligned.sortedByCoord.out.bam"),md,"GSE274560"),c(2L,1L)))
bad(sample_bijection(c("UH-AAligned.sortedByCoord.out.bam","UH-AAligned.sortedByCoord.out.bam"),md,"GSE274560"))
bad(sample_bijection(c("UH-AAligned.sortedByCoord.out.bam","UH-CAligned.sortedByCoord.out.bam"),md,"GSE274560"))
bad(sample_bijection(c("UH-AAligned.sortedByCoord.out.bam","UH-BAligned.sortedByCoord.out.bam","UH-C.bam"),md,"GSE274560"))
# Full-rank paired donor designs and estimable cytokine interactions, including
# an intentionally confounded negative case. Numbers here are synthetic tests.
grp<-factor(rep(c("control","TWEAK","TNF","IL17","TWEAK_TNF","TWEAK_IL17"),each=3));d<-model.matrix(~0+grp);colnames(d)<-levels(grp)
c<-limma::makeContrasts(TWEAK_TNF-TNF-TWEAK+control,TWEAK_IL17-IL17-TWEAK+control,levels=d)
stopifnot(qr(d)$rank==6,all(colSums(c)==0))
donor<-rep(1:3,each=4);state<-rep(c("PN_basal","PP_basal","PN_spinous","PP_spinous"),3)
d<-model.matrix(~0+factor(state)+factor(donor));colnames(d)<-make.names(colnames(d));stopifnot(qr(d)$rank==ncol(d),nrow(d)>ncol(d))
conf<-model.matrix(~factor(rep(1:2,each=3))+factor(rep(c("PN","PP"),each=3)));stopifnot(qr(conf)$rank<ncol(conf))
# Confirm the fitted interaction has one observation per donor and equals the
# explicit mean of donor difference-in-differences, rather than a cell model.
set.seed(81);xx<-matrix(rnbinom(300*12,mu=100,size=5),300,12,dimnames=list(paste0("TEST",1:300),paste0("PB",1:12)))
mm<-data.frame(donor=as.character(donor),disease=sub("_.*","",state),state=sub("^[^_]+_","",state),row.names=colnames(xx))
oo<-tempfile();dir.create(oo);saved_enrich<-enrich;enrich<-function(...)invisible(NULL)
paired_did(xx,mm,"spinous",oo)
zz<-read.delim(file.path(oo,"differential.tsv"));dd<-read.delim(file.path(oo,"donor_DID_logCPM.tsv"),check.names=FALSE)
stopifnot(ncol(dd)==4,all(abs(zz$log2FC-rowMeans(as.matrix(dd[-1])))<1e-10),all(zz$CI_L<=zz$log2FC),all(zz$CI_R>=zz$log2FC))
bad(paired_did(xx[,1:8],mm[1:8,],"spinous",oo));enrich<-saved_enrich
saved_enrich<-enrich;enrich<-function(...)invisible(NULL)
po<-tempfile();dir.create(po);ix<-c(1,2,5,6,9,10)
fitcounts(xx[,ix],rep(c("PN","PP"),3),"PN",po,rep(c("D1","D2","D3"),each=2))
stopifnot(file.exists(file.path(po,"PP","differential.tsv")))
enrich<-saved_enrich
if(Sys.getenv("TEST_REAL_DATA")=="1") {
 Sys.setenv(PUBLIC_DATA_CACHE="evidence")
 dir.create("preflight",showWarnings=FALSE)
 stopifnot(idsymbol('"ENSG00000148180.16|GSN"')=="GSN",is.na(idsymbol("not_a_real_gene")))
 for(acc in c("GSE274560","GSE171170")) {
  o<-file.path("preflight",acc);dir.create(o,showWarnings=FALSE)
  if(acc=="GSE274560")x<-countmatrix(acc,"GSE274560_merged_gene_counts.txt.gz",paste0("GSM",8452907:8452922),rep(c("healthy","lesional"),each=8),o)
  else x<-countmatrix(acc,"GSE171170_All_Counts.tsv.gz",paste0("GSM",5220261:5220278),rep(1:6,each=3),o)
  stopifnot(!anyDuplicated(colnames(x)),all(x==round(x)));cat(acc,dim(x),"bijection PASS\n")
 }
 # All 33 actual library schemas, not just the first file or a synthetic CSV.
 f<-"evidence/GSE173706_RAW.tar";td<-tempfile();dir.create(td);untar(f,exdir=td);ff<-list.files(td,pattern="csv.gz$",full.names=TRUE,recursive=TRUE);stopifnot(length(ff)==33)
 sc<-lapply(ff,function(p){x<-readsc(p);lab<-annotate(x);cat(basename(p),nrow(x),ncol(x),"PASS\n");data.frame(library=basename(p),genes=nrow(x),cells=ncol(x),basal=sum(lab=="basal"),spinous=sum(lab=="spinous"),granular=sum(lab=="granular"))})
 put(do.call(rbind,sc),"preflight/all33_schema.tsv")
 m<-meta("GSE254707");a<-data.table::fread("evidence/GSE254707_geo_sub_scRNAseq_FACS_data.tsv.gz")
 cid<-sub("^GSM[0-9]+_(.*)\\.txt\\.gz$","\\1",basename(m$supplementary_file_1))
 stopifnot(nrow(m)==4988,!anyDuplicated(cid),all(cid%in%a$cell.id),setequal(unique(m$class),c("singlet","doublet")),length(unique(m$donor))==8)
 h<-strsplit(readLines(gzfile("evidence/GSE254707_geo_sub_scRNAseq_HLA_counts_final.tsv.gz"),n=1),"\t",fixed=TRUE)[[1]]
 stopifnot(all(cid%in%clean_id(h)));cat("254707 explicit donor/disease/singlet/count join PASS\n")
 for(acc in c("GSE316224","GSE316225"))stopifnot(all(meta(acc)$organism_ch1=="Mus musculus"))
}
cat("PUBLIC SKIN PARSER/DESIGN TESTS PASSED\n")
