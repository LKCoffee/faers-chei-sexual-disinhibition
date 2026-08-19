# R dual-blind cross-check of the exact (mid-p NCHG) CIs that the Python arm writes to
#   results/python/c1_exact_ci_classext_20260619.csv   (donepezil / chei_class / rivastigmine / galantamine, sexual, all-window)
#   results/python/exact_ci_supplement.csv             (galantamine reward/impulse; donepezil C2 indication-restricted)
# The estimator functions are VERBATIM from R/focus_chei_lean.R. Every row must print MATCH.
# Run from the repository root:  Rscript verify/exact_ci_classext_crosscheck.R
fisher_exact_ci <- function(a, b, c, d, alpha = 0.05) {
  m <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  ft <- tryCatch(fisher.test(m, conf.level = 1 - alpha), error = function(e) NULL)
  if (is.null(ft)) return(list(lo = NA_real_, hi = NA_real_, est = NA_real_))
  ci <- ft$conf.int
  list(lo = unname(ci[1]), hi = unname(ci[2]), est = unname(ft$estimate))
}
nchg_probs <- function(n1, n2, m1, log_psi) {
  lo <- max(0L, m1 - n2); hi <- min(n1, m1); ks <- lo:hi
  logc <- lchoose(n1, ks) + lchoose(n2, m1 - ks) + ks * log_psi
  mx <- max(logc); w <- exp(logc - mx); p <- w / sum(w)
  names(p) <- as.character(ks); p
}
fisher_midp_ci <- function(a, b, c, d, alpha = 0.05) {
  n1 <- a + b; n2 <- c + d; m1 <- a + c; N <- a + b + c + d
  if (n1 == 0 || n2 == 0 || m1 == 0 || (b + d) == 0 || N == 0) return(list(lo = 0, hi = Inf))
  lo_k <- max(0L, m1 - n2); hi_k <- min(n1, m1); target <- alpha / 2
  tail_ge <- function(lp){p<-nchg_probs(n1,n2,m1,lp);ks<-as.integer(names(p));sum(p[ks>=a])-0.5*p[[as.character(a)]]}
  tail_le <- function(lp){p<-nchg_probs(n1,n2,m1,lp);ks<-as.integer(names(p));sum(p[ks<=a])-0.5*p[[as.character(a)]]}
  if (a <= lo_k) { lo <- 0 } else if (tail_ge(-50) > target) { lo <- 0 } else {
    lp1<--50;lp2<-50; for(i in 1:200){mid<-(lp1+lp2)/2; if(tail_ge(mid)<target) lp1<-mid else lp2<-mid}; lo<-exp((lp1+lp2)/2) }
  if (a >= hi_k) { hi <- Inf } else if (tail_le(50) > target) { hi <- Inf } else {
    lp1<--50;lp2<-50; for(i in 1:200){mid<-(lp1+lp2)/2; if(tail_le(mid)>target) lp1<-mid else lp2<-mid}; hi<-exp((lp1+lp2)/2) }
  list(lo = lo, hi = hi)
}
cells <- list(donepezil=c(65,32417,6,15432), chei_class=c(89,52543,4,13166),
              rivastigmine=c(23,17339,5,19097), galantamine=c(8,3802,7,20551),
              # exact_ci_supplement.csv (v1.0.2): the two article-reported exact CIs
              # that the pipelines' sexual-only exact-CI branch never wrote out
              galantamine_reward_impulse=c(4,3806,43,20515),
              donepezil_C2_indication=c(41,8467,1,3940))
py <- list(donepezil=c(2.366,13.1409), chei_class=c(2.2428,17.8919),
           rivastigmine=c(2.0238,14.9767), galantamine=c(2.1722,17.904),
           galantamine_reward_impulse=c(0.1531,1.2871),
           donepezil_C2_indication=c(3.6919,390.361))
cat(sprintf("%-27s %4s %6s %3s %6s | %-20s | %-19s | %s\n","exposure","a","b","c","d","R_midp_CI","R_fisher_exact","vs Python midp"))
for (nm in names(cells)) {
  v<-cells[[nm]]; a<-v[1]; b<-v[2]; cc<-v[3]; d<-v[4]
  mp<-fisher_midp_ci(a,b,cc,d); fe<-fisher_exact_ci(a,b,cc,d)
  rlo<-round(mp$lo,4); rhi<-if(is.finite(mp$hi)) round(mp$hi,4) else Inf
  ok<-if(abs(rlo-py[[nm]][1])<0.001 && abs(rhi-py[[nm]][2])<0.001) "MATCH" else "**DIFF**"
  cat(sprintf("%-27s %4d %6d %3d %6d | [%s, %s] | [%s, %s] | %s\n",
      nm,a,b,cc,d,rlo,rhi,round(fe$lo,4),round(fe$hi,4),ok))
}
