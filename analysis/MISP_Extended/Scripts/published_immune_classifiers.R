# Local numerical adaptation of published HCC immune classifiers.
# NTP numerical core: Y. Hoshida, NTPez.R (GenePattern official repository),
# commit df0ff770601f0e3b0f5233ed4fd148d5d42abc8d, accessed 2026-11-14.
# Original NTPez source is not redistributed in this package; see README.
# No patient-level data are bundled; only base R is used.

options(stringsAsFactors=FALSE, digits=17, warn=1)
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args)) args[1] else "."
stopifnot(dir.exists(root)) # Keep relative ASCII path on Windows locale builds.
src <- file.path(root, "Public_Resources", "immune_classification")
indir <- file.path(root, "Inputs", "Immune_Classification")
outdir <- file.path(root, "Analysis", "Published_Immune_Classification")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

write_tsv <- function(x, path) write.table(x, path, sep="\t", row.names=FALSE,
                                         quote=FALSE, na="NA")
read_expression <- function(path) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  x <- read.delim(con, check.names=FALSE)
  genes <- x[[1]]
  stopifnot(!anyDuplicated(genes), !anyDuplicated(names(x)[-1]))
  z <- as.matrix(x[-1]); storage.mode(z) <- "double"
  rownames(z) <- genes
  z
}

# These seven one-to-one historical identities were verified directly against
# HGNC. Exact published symbols take priority when already present in the data.
approved_alias <- c(FYB="FYB1", FAM26F="CALHM6", FAM150B="ALKAL2",
                    IGJ="JCHAIN", CTGF="CCN2", CYR61="CCN1", MGC29506="MZB1")
resolve_symbols <- function(symbols, universe, cohort=NA_character_) {
  mapped <- symbols
  policy <- rep("exact", length(symbols))
  for (j in seq_along(symbols)) {
    s <- symbols[j]
    if (!s %in% universe) {
      if (identical(cohort,"GEO") && s=="C11orf96" && "AG2" %in% universe) {
        # AG2 alone is ambiguous (also an AGR2 alias). GPL13667 has exactly
        # one AG2 probe, 11719899_at, annotated Entrez 387763 = HGNC C11orf96;
        # AGR2 is Entrez 10551. Stable platform ID evidence resolves this.
        mapped[j] <- "AG2"; policy[j] <- "HGNC_and_GPL13667_Entrez387763_identity"
      } else if (s %in% names(approved_alias) && approved_alias[[s]] %in% universe) {
        mapped[j] <- approved_alias[[s]]; policy[j] <- "HGNC_verified_identity"
      } else { mapped[j] <- NA_character_; policy[j] <- "missing" }
    }
  }
  data.frame(published_symbol=symbols, expression_symbol=mapped, mapping=policy)
}

# Matches the unweighted, cosine, row.std, within.sig=F numerical path of
# official NTPez.R. The published three-column Table 8 has no weights.
# Legacy GenePattern BH.FDR is preserved, and standard monotonic BH is added.
ntp_core <- function(expression, feature_genes, feature_class,
                     nresmpl=1000L, seed=7392854L, progress=FALSE) {
  stopifnot(length(feature_genes)==length(feature_class),
            all(feature_class %in% c(1L,2L)), all(feature_genes %in% rownames(expression)))
  means <- rowMeans(expression)
  sds <- apply(expression, 1L, sd)
  stopifnot(all(is.finite(expression)), all(is.finite(sds)), all(sds>0))
  z <- (expression-means)/sds
  sig <- z[match(feature_genes, rownames(z)),,drop=FALSE]
  # Matrix rows permit duplicate IGHM/TRBC1 features with distinct row IDs;
  # original data.frame rownames would reject these duplicate Table 8 IDs.
  temps <- lapply(1:2, function(k) as.numeric(feature_class==k))
  stopifnot(all(vapply(temps, function(v) sum(v)>0, logical(1))))
  m <- ncol(z); k <- nrow(sig)
  lab <- integer(m); d <- p <- rep(NA_real_,m)
  sim <- matrix(NA_real_, m, 2L)
  set.seed(seed)
  for (i in seq_len(m)) {
    cur <- sig[,i]
    sims <- vapply(temps, function(tt) sum(tt*cur)/(sqrt(sum(tt^2))*sqrt(sum(cur^2))), numeric(1))
    sim[i,] <- sims
    lab[i] <- if(sims[1]>=sims[2]) 1L else 2L
    d[i] <- 1-sims[lab[i]]
    rnd <- matrix(0, nrow=k, ncol=nresmpl)
    # Cache the full sample vector once; this is numerically identical to
    # repeatedly selecting the matrix column and avoids 1000 large copies.
    current_universe <- z[,i]
    for (b in seq_len(nresmpl)) rnd[,b] <- sample(current_universe, k, replace=FALSE)
    null <- unlist(lapply(temps, function(tt) {
      # Same arithmetic and pooled two-template null as the original code.
      prod <- apply(t(t(rnd)*tt), 2L, sum)
      squares <- apply(rnd^2, 2L, sum)
      1-prod/(sqrt(squares)*sqrt(sum(tt^2)))
    }), use.names=FALSE)
    p[i] <- rank(c(d[i],null))[1]/(length(null)+1L)
    if (progress && (i%%25L==0L || i==m)) cat("NTP",i,"/",m,"\n")
  }
  legacy <- pmin(1,p*m/rank(p))
  bh <- p.adjust(p, "BH")
  data.frame(sample_id=colnames(z), nearest_class=ifelse(lab==1L,"Immune","Rest"),
    cosine_Immune=sim[,1], cosine_Rest=sim[,2], nearest_distance=d,
    nominal_p=p, q_GenePattern_legacy=legacy, q_standard_BH=bh,
    high_confidence_class_legacy=ifelse(legacy<0.05,ifelse(lab==1L,"Immune","Rest"),"Unclassified"),
    high_confidence_class_BH=ifelse(bh<0.05,ifelse(lab==1L,"Immune","Rest"),"Unclassified"),
    Immune_positive_legacy=(lab==1L & legacy<0.05),
    Immune_positive_BH=(lab==1L & bh<0.05))
}

# Weighted single-sample GSEA, area under the running enrichment curve.
# GenePattern normalizes the sample (rank or none) and THEN z-scores its
# ordered values before applying abs(z)^alpha. This is distinct from the
# default correl.type=rank path in the later Broad ssGSEA2 implementation.
ssgsea_one <- function(values, hit, alpha=0.75, normtype="rank") {
  n <- length(values); nh <- sum(hit)
  stopifnot(nh>0,nh<n,all(is.finite(values)))
  normed <- if(normtype=="rank") rank(values,ties.method="average")*10000/n else values
  ord <- order(normed, decreasing=TRUE)
  hit <- hit[ord]
  zz <- (normed-mean(normed))/sd(normed)
  w <- abs(zz[ord])^alpha
  phit <- cumsum(ifelse(hit,w,0))/sum(w[hit])
  pmiss <- cumsum(!hit)/(n-nh)
  sum(phit-pmiss)
}
ssgsea_scores <- function(expression, genes, alpha=0.75, normtype="rank") {
  hit <- rownames(expression) %in% genes
  stopifnot(sum(hit)>=10L)
  # Execute the actual official GenePattern numerical function, not a
  # differently weighted implementation under the same method name.
  gp <- new.env(parent=globalenv())
  sys.source(file.path(src,"ssGSEA_GP_ssGSEA.Library.R"),envir=gp)
  if(normtype=="rank") {
    expression <- apply(expression,2L,rank,ties.method="average")*10000/nrow(expression)
  }
  gp$Project.to.GeneSet(expression,weight=alpha,gene.set=genes)$ES.vector
}

feature <- read.delim(file.path(src,"Sia2017_Table8_original_classifier_features.tsv"),check.names=FALSE)
inflamed <- read.delim(file.path(src,"Montironi_20_gene_Inflamed_signature.tsv"),check.names=FALSE)$gene
all_summary <- list(); coverage <- list(); filters <- list(); run_settings <- list()
cohorts <- if(length(args)>=2L && args[2] %in% c("TCGA","GEO")) args[2] else c("TCGA","GEO")
audit_only <- "--audit-only" %in% args
reuse_ntp <- audit_only || "--ssgsea-only" %in% args
for (cohort in cohorts) {
  n_expected <- if(cohort=="TCGA") 371L else 205L
  path <- file.path(indir,paste0(cohort,"_",n_expected,"_full_expression.tsv.gz"))
  x <- read_expression(path)
  stopifnot(ncol(x)==n_expected)
  nonfinite <- rowSums(!is.finite(x))>0L
  variable <- apply(x,1L,sd)>0
  kept <- !nonfinite & !is.na(variable) & variable
  filters[[cohort]] <- data.frame(cohort=cohort,input_rows=nrow(x),input_samples=ncol(x),
    nonfinite_rows=sum(nonfinite),zero_variance_rows=sum(!nonfinite & !variable,na.rm=TRUE),
    NTP_null_universe_rows=sum(kept),ssGSEA_universe_rows=sum(!nonfinite))
  mapping <- resolve_symbols(feature$Gene_name_original,rownames(x),cohort)
  mapping <- cbind(cohort=cohort,feature[,c("row_id","source_page","class")],mapping)
  mapping$finite_variable <- !is.na(mapping$expression_symbol) & mapping$expression_symbol %in% rownames(x)[kept]
  coverage[[paste0(cohort,"_Sia")]] <- mapping
  write_tsv(mapping,file.path(outdir,paste0(cohort,"_Sia2017_feature_mapping.tsv")))
  for (mode in c("112_published_feature_rows","110_unique_published_symbols")) {
    active <- mapping$finite_variable
    if (mode=="110_unique_published_symbols") active <- active & !duplicated(mapping$published_symbol)
    ff <- mapping[active,]
    cat(cohort,mode,"features",nrow(ff),"of",ifelse(mode=="112_published_feature_rows",112,110),"\n")
    result_path <- file.path(outdir,paste0(cohort,"_Sia2017_NTP_",mode,".tsv"))
    if(reuse_ntp) {
      stopifnot(file.exists(result_path))
      result <- read.delim(result_path,check.names=FALSE)
      stopifnot(identical(result$sample_id,colnames(x)),all(result$n_matched_feature_rows==nrow(ff)))
    } else result <- ntp_core(x[kept,,drop=FALSE],ff$expression_symbol,
      ifelse(ff$class=="Immune class",1L,2L),progress=TRUE)
    result$cohort <- cohort; result$feature_mode <- mode
    result$n_matched_feature_rows <- nrow(ff)
    result$n_matched_unique_symbols <- length(unique(ff$expression_symbol))
    result$n_Immune_feature_rows <- sum(ff$class=="Immune class")
    result$n_Rest_feature_rows <- sum(ff$class=="Rest")
    result$n_null_universe_genes <- sum(kept)
    if(!reuse_ntp) write_tsv(result,result_path)
    all_summary[[paste(cohort,mode)]] <- data.frame(cohort=cohort,classifier="Sia2017_NTP",mode=mode,
      n_samples=ncol(x),matched_rows=nrow(ff),matched_unique_genes=length(unique(ff$expression_symbol)),
      Immune_positive_legacy=sum(result$Immune_positive_legacy),Immune_positive_BH=sum(result$Immune_positive_BH),
      legacy_vs_BH_discordant=sum(result$Immune_positive_legacy!=result$Immune_positive_BH))
  }
  map20 <- resolve_symbols(inflamed,rownames(x)[!nonfinite],cohort)
  coverage[[paste0(cohort,"_Montironi")]] <- cbind(cohort=cohort,map20)
  write_tsv(cbind(cohort=cohort,map20),file.path(outdir,paste0(cohort,"_Montironi2023_20gene_mapping.tsv")))
  # Rank-based ssGSEA does not need across-patient gene standardization.
  xx <- x[!nonfinite,,drop=FALSE]
  g20 <- na.omit(map20$expression_symbol)
  ss <- data.frame(sample_id=colnames(x),cohort=cohort,n_signature_genes=length(g20),n_universe_genes=nrow(xx))
  for (alpha in c(0.75,0,0.25)) {
    tag <- if(alpha==0.75) "default075" else if(alpha==0) "unweighted0" else "sensitivity025"
    score <- ssgsea_scores(xx,g20,alpha)
    cutoff <- unname(quantile(score,probs=2/3,type=7))
    ss[[paste0("ssGSEA_",tag)]] <- score
    ss[[paste0("upper_tertile_cutoff_",tag)]] <- cutoff
    ss[[paste0("Inflamed_",tag)]] <- score>cutoff
  }
  for(alpha in c(0.75,0.25)) {
    tag <- if(alpha==0.75) "none075" else "none025"
    score <- ssgsea_scores(xx,g20,alpha,normtype="none")
    cutoff <- unname(quantile(score,probs=2/3,type=7))
    ss[[paste0("ssGSEA_",tag)]] <- score
    ss[[paste0("upper_tertile_cutoff_",tag)]] <- cutoff
    ss[[paste0("Inflamed_",tag)]] <- score>cutoff
  }
  ss$class_default075 <- ifelse(ss$Inflamed_default075,"Inflamed","Non-inflamed")
  if(!audit_only) write_tsv(ss,file.path(outdir,paste0(cohort,"_Montironi2023_ssGSEA_20gene.tsv")))
  checkpoint <- list(filters=filters[[cohort]],Sia_mapping=mapping,
    Montironi_mapping=cbind(cohort=cohort,map20),summary=do.call(rbind,all_summary[startsWith(names(all_summary),cohort)]))
  saveRDS(checkpoint,file.path(outdir,paste0(cohort,"_audit_checkpoint.rds")))
}
checkpoints <- lapply(list.files(outdir,pattern="_audit_checkpoint[.]rds$",full.names=TRUE),readRDS)
write_tsv(do.call(rbind,lapply(checkpoints,`[[`,"filters")),file.path(outdir,"expression_universe_filter_audit.tsv"))
write_tsv(do.call(rbind,lapply(checkpoints,`[[`,"Sia_mapping")),file.path(outdir,"Sia2017_feature_mapping.tsv"))
write_tsv(do.call(rbind,lapply(checkpoints,`[[`,"Montironi_mapping")),file.path(outdir,"Montironi2023_20gene_mapping.tsv"))
write_tsv(do.call(rbind,lapply(checkpoints,`[[`,"summary")),file.path(outdir,"NTP_classification_summary.tsv"))
capture.output(sessionInfo(),file=file.path(outdir,"R_sessionInfo.txt"))
capture.output(list(seed=7392854L,nresmpl=1000L,RNGkind=RNGkind(),NTP_method="row.std;unweighted;cosine;pooled_two_template_null;1000_draws_without_replacement",NTP_legacy_FDR="p*m/rank(p),cap1",standard_BH="p.adjust(p,BH)",ssGSEA="OfficialGenePatternProject.to.GeneSet;sample_norm_rank;abs(zscore(sample_normed_expression))^0.75;area_under_RES;strictly_greater_than_type7_two_thirds_quantile;none_normalization_and_alpha0/.25_sensitivities"),file=file.path(outdir,"run_settings.txt"))
cat("COMPLETE published classifiers\n")
