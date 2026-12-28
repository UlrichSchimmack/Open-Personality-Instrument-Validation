# Refit the complete ESCS BFI/Mini-Markers MTMM model in lavaan.
# Usage: Rscript run_BFI_MTMM_lavaan.R [path/to/raw_ESCS_data.dat] [--no-se]
#    or: Rscript run_BFI_MTMM_lavaan.R --moments [--no-se]
# Install first: install.packages("lavaan")
# The --moments mode uses rounded, direction-keyed Mplus sample statistics.
# The raw-data mode is the actual cross-software replication.

library(lavaan)
script_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
here <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
args <- commandArgs(TRUE)
use_moments <- "--moments" %in% args
no_se <- "--no-se" %in% args
paths <- args[!startsWith(args, "--")]
read_names <- function(f) scan(file.path(here, f), what=character(), quiet=TRUE)
allnames <- read_names("data_columns.txt")
usevars <- read_names("analysis_columns.txt")
reverse <- read_names("reverse_key.txt")
ref <- read.csv(file.path(here, "mplus_parameter_reference.csv"), stringsAsFactors=FALSE,
                na.strings="NA")
reference.cov <- as.matrix(read.csv(file.path(here,"mplus_sample_covariance.csv"),
                                     row.names=1, check.names=FALSE))
reference.means <- read.csv(file.path(here,"mplus_sample_means.csv"),stringsAsFactors=FALSE)
reference.mu <- setNames(reference.means$mean,reference.means$variable)
reference.cov <- reference.cov[usevars,usevars]
reference.mu <- reference.mu[usevars]

if (!use_moments) {
  candidates <- c(paths, file.path(here,c("ESCS_self_avgP_N542.dat","ESCS_self_peer.dat")),
                  file.path(getwd(),c("ESCS_self_avgP_N542.dat","ESCS_self_peer.dat")))
  filename <- candidates[file.exists(candidates)][1]
  if (is.na(filename)) stop("Raw ESCS file not found. Supply the exact Mplus data filename, or use --moments.")
  cat("Reading raw data:", filename,"\n")
  # Mplus FREE format, headerless, whitespace-separated; -99 = missing.
  dat <- read.table(filename, header=FALSE, na.strings="-99",
                    colClasses="numeric", comment.char="", quote="")
  if (ncol(dat) != length(allnames)) stop("The data file does not match the 178 columns in the final Mplus NAMES list.")
  names(dat) <- allnames
  for (v in reverse) dat[[v]] <- 6 - dat[[v]]
  dat <- dat[,usevars,drop=FALSE]
  dat <- dat[complete.cases(dat),,drop=FALSE]
  n <- nrow(dat)
  if (n != 542) stop("The exact final data should provide 542 complete rows, got ",n,". Check the data and missing-value coding.")
  # Mplus ML uses divisor N (not N-1).
  moment.delta <- max(abs(cov(dat)*(n-1)/n-reference.cov))
  mean.delta <- max(abs(colMeans(dat)-reference.mu))
  cat("Maximum raw vs printed ML covariance difference:",moment.delta,"\n")
  cat("Maximum raw vs printed mean difference:",mean.delta,"\n")
  if (moment.delta>0.0015 || mean.delta>0.0015)
    stop("Data moments do not match the final Mplus output. Check file version, column order and whether values were already reverse-keyed. Do not compare fit until resolved.")
} else {
  n <- 542
  cat("Using rounded Mplus sample moments. Expect small approximate differences, not exact replication.\n")
}

# Every loading, observed/latent variance, explicit covariance, and mean is
# specified. Turn off lavaan's automatic marker and covariance conventions,
# matching MODEL=NOCOV in Mplus. All latent intercepts are zero.
syntax <- paste(readLines(file.path(here,"BFI_MTMM.lavaan")),collapse="\n")
pt <- lavaanify(syntax, meanstructure=TRUE, fixed.x=FALSE, auto=FALSE,
                  auto.fix.first=FALSE, auto.fix.single=FALSE, auto.var=FALSE,
                  auto.cov.lv.x=FALSE, auto.cov.y=FALSE, int.ov.free=FALSE,
                  int.lv.free=FALSE, ceq.simple=TRUE)

# Match the translated parameters to the verified Mplus TECH1 IDs and estimates.
# Use Mplus estimates as starting values, not as fixed parameters.
# Equality-constrained entries have the same TECH1 parameter number.
getkey <- function(a,o,b) {
  b[o=="~1"] <- ""
  paste(a,o,b,sep="|")
}
key <- getkey(ref$lhs,ref$op,ref$rhs)
match.index <- match(getkey(pt$lhs,pt$op,pt$rhs),key)
# ~~ is symmetric, so lavaan may have changed the order of the names.
flip <- which(is.na(match.index) & pt$op=="~~")
match.index[flip] <- match(getkey(pt$rhs[flip],pt$op[flip],pt$lhs[flip]),key)
present <- which(!is.na(match.index))
if (length(unique(match.index[present])) != nrow(ref))
  stop("lavaan parameter table is missing translated Mplus parameters.")
free.rows <- which(pt$free>0)
if (any(is.na(match.index[free.rows]))) stop("Unexpected free lavaan parameters.")
if (any((pt$free[present]>0) != (ref$mplus_id[match.index[present]]>0)))
  stop("Free/fixed mismatch: check lavaan version and automatic identification options.")
# Parameter IDs need not be numerically identical, but partition must match.
pairs <- unique(data.frame(lavaan_id=pt$free[free.rows],
                           mplus_id=ref$mplus_id[match.index[free.rows]]))
if (nrow(pairs)!=745L || anyDuplicated(pairs$lavaan_id) || anyDuplicated(pairs$mplus_id))
  stop("Equality classes do not match the 745 unique Mplus free parameters.")
# Check all fixed translated loadings as well.
fixed.rows <- present[pt$free[present]==0L]
if (any(abs(pt$ustart[fixed.rows]-ref$estimate[match.index[fixed.rows]])>1e-8, na.rm=TRUE))
  stop("Fixed-value mismatch.")
pt$ustart[free.rows] <- ref$estimate[match.index[free.rows]]
cat("Verified all",nrow(ref),"explicit parameters and 745 unique free parameters.\n")

opts <- list(model=pt, estimator="ML", likelihood="normal",
             meanstructure=TRUE, fixed.x=FALSE, information="observed",
             observed.information="hessian", test="standard",
             se=if (no_se) "none" else "standard", ceq.simple=TRUE,
             control=list(iter.max=4000L, eval.max=8000L))
if (use_moments) {
  opts$sample.cov <- reference.cov
  opts$sample.mean <- reference.mu
  opts$sample.nobs <- n
  opts$sample.cov.rescale <- FALSE
} else {
  opts$data <- dat
  opts$missing <- "listwise"
}
fit <- do.call(lavaan,opts)
stopifnot(lavInspect(fit,"converged"))
output <- file.path(here,"lavaan_results")
dir.create(output,showWarnings=FALSE)
saveRDS(fit,file.path(output,"BFI_MTMM_fit.rds"))
fm <- fitMeasures(fit,c("npar","chisq","df","cfi","tli","rmsea","srmr","logl","aic","bic"))
comparison <- data.frame(metric=names(fm),lavaan=as.numeric(fm),
 mplus=c(745,20298.072,13619,.881,.878,.030,.056,-99859.197,201208.395,204408.368))
comparison$difference <- comparison$lavaan-comparison$mplus
print(comparison,row.names=FALSE)
write.csv(comparison,file.path(output,"fit_comparison.csv"),row.names=FALSE)
if (fm["df"]!=13619) warning("Degrees of freedom do not match Mplus.")
if (!use_moments && abs(fm["chisq"]-20298.072)>.1)
  warning("Fit differs from Mplus. Inspect convergence, data and local solutions.")
pe <- parameterEstimates(fit,ci=!no_se)
if (is.null(pe$se)) pe$se <- NA_real_
cat("Maximum gradient:",max(abs(lavInspect(fit,"gradient"))),"\n")
write.csv(pe,file.path(output,"lavaan_parameter_estimates.csv"),row.names=FALSE)
mm <- match(key,getkey(pe$lhs,pe$op,pe$rhs))
flip <- which(is.na(mm)&ref$op=="~~")
mm[flip] <- match(getkey(ref$rhs[flip],ref$op[flip],ref$lhs[flip]),getkey(pe$lhs,pe$op,pe$rhs))
stopifnot(!anyNA(mm))
pc <- transform(ref,lavaan_estimate=pe$est[mm],lavaan_se=pe$se[mm])
pc$difference <- pc$lavaan_estimate-pc$estimate
write.csv(pc,file.path(output,"parameter_comparison.csv"),row.names=FALSE)
cat("Largest absolute difference from Mplus printed parameter estimates:",
    max(abs(pc$difference)),"\n")
dref <- read.csv(file.path(here,"mplus_derived_reference.csv"))
dmatch <- match(dref$label,pe$lhs[pe$op==":="])
dpe <- pe[pe$op==":=",]
stopifnot(!anyNA(dmatch))
dref$lavaan_estimate <- dpe$est[dmatch]
dref$lavaan_se <- dpe$se[dmatch]
dref$lavaan_difference <- dref$lavaan_estimate-dref$estimate
write.csv(dref,file.path(output,"derived_comparison.csv"),row.names=FALSE)

# Scale variance decompositions from the *lavaan* estimates (not Mplus).
mat <- lavInspect(fit,"est")
L <- mat$lambda; P <- mat$psi; T <- mat$theta
Sigma <- L %*% P %*% t(L) + T
D <- c("n","e","o","a","c")
sets <- list(
 B10=list(n=c(2,8),e=c(2,8),o=c(4,9),a=c(1,5),c=c(1,5)),
 B15=list(n=c(2,4,8),e=c(1,2,8),o=c(1,4,6),a=c(4,7,8),c=c(1,5,7)),
 B44=list(n=1:8,e=1:8,o=1:10,a=1:9,c=1:9)
)
sets <- lapply(sets,function(z) setNames(lapply(D,function(d) paste0(d,z[[d]])),D))
sets$M40 <- setNames(lapply(D,function(d) paste0("mm_",d,1:8)),D)
sets$A84 <- Map(c,sets$B44,sets$M40)
fac <- colnames(L)
cats <- list(common=D, eval=grep("_eval$",fac,value=TRUE),
 rater_domain=grep("^[sp]_[neoac]$",fac,value=TRUE),
 facet=grep("^[sp]_[neoac]+_f[0-9]+$",fac,value=TRUE),
 item=grep("^i_",fac,value=TRUE),rset=grep("_rset$",fac,value=TRUE))
stopifnot(setequal(unlist(cats),fac),!anyDuplicated(unlist(cats)))
for (i in seq_len(length(cats)-1)) for (j in (i+1):length(cats))
  stopifnot(max(abs(P[cats[[i]],cats[[j]],drop=FALSE]))<1e-8)
rows <- list()
for (instrument in names(sets)) for (r in c("s","p")) for (d in D) {
  items <- paste0(r,"_",sets[[instrument]][[d]])
  w <- colSums(L[items,,drop=FALSE])
  total <- sum(Sigma[items,items,drop=FALSE])
  v <- sapply(cats,function(k) drop(t(w[k]) %*% P[k,k,drop=FALSE] %*% w[k]))
  intended <- unname(w[d]^2*P[d,d])
  m <- paste0(r,"_",d)
  matching <- unname(w[m]^2*P[m,m])
  v["residual"] <- sum(T[items,items,drop=FALSE])
  v <- c(intended=intended,other_domains=unname(v["common"]-intended),v[names(v)!="common"])
  stopifnot(abs(sum(v)-total)<1e-7)
  z <- as.list(100*v/total)
  rows[[length(rows)+1L]] <- data.frame(instrument=instrument,rater=toupper(r),
    domain=toupper(d),score_variance=total,z,matching=100*matching/total,
    combined=100*(matching+intended)/total,check.names=FALSE)
}
valid <- do.call(rbind,rows)
write.csv(valid,file.path(output,"lavaan_variance_decomposition.csv"),row.names=FALSE)
valid.ref <- read.csv(file.path(here,"mplus_reference_validity.csv"))
valid.cmp <- merge(valid,valid.ref[,c("instrument","rater","domain","intended")],
                    by=c("instrument","rater","domain"),suffixes=c("_lavaan","_mplus"))
valid.cmp$difference <- valid.cmp$intended_lavaan-valid.cmp$intended_mplus
write.csv(valid.cmp,file.path(output,"validity_comparison.csv"),row.names=FALSE)
print(aggregate(cbind(intended_lavaan,intended_mplus,difference)~instrument+rater,
                data=valid.cmp,FUN=mean),row.names=FALSE)
sink(file.path(output,"session_and_summary.txt"))
print(sessionInfo())
print(summary(fit,fit.measures=TRUE,standardized=TRUE))
sink()
cat("Results saved in:",output,"\n")
