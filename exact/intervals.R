#!/usr/bin/env Rscript
# Post hoc conditional exact 95% intervals for the odds ratio.
# Run from the unpacked root: Rscript --vanilla exact/intervals.R --out NEW_DIRECTORY
# Requires base R with stats and utils only. The supplied aggregate counts are inputs.
options(stringsAsFactors = FALSE, warn = 2, digits = 17, OutDec = ".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || args[1L] != "--out" || !nzchar(args[2L])) {
  stop("Usage: Rscript --vanilla exact/intervals.R --out NEW_DIRECTORY")
}
out <- args[2L]
if (file.exists(out)) stop("Use a new output directory.")
if (!file.exists("published_results/pt_specification_results.csv.gz")) {
  stop("Run from the root of the unpacked Supplementary File S1 archive.")
}
get_tab <- function(file) {
  z <- if (grepl("\\.gz$", file)) gzfile(file, "rt") else file(file, "rt")
  on.exit(close(z))
  read.csv(z, check.names = FALSE, na.strings = "", comment.char = "")
}
write_tab <- function(dat, filename) {
  # Preserve all significant digits on numeric readback. Inf denotes no finite upper bound.
  for (k in names(dat)) {
    if (is.double(dat[[k]])) {
      val <- dat[[k]]
      dat[[k]] <- ifelse(is.na(val), NA_character_, sprintf("%.17g", val))
    }
  }
  write.csv(dat, file.path(out, filename), row.names = FALSE, na = "", quote = TRUE)
}

# With both margins fixed, the conditional mass at X=x is proportional to
# choose(E,x)*choose(C,K-x)*OR^x. E and C are report counts, K=a+c.
# Exact inversion uses two inclusive one-sided tails, 0.025 each. The 0.5
# adjustment and asymptotic standard error apply to the Wald screen only.
ci <- function(a, b, c, d) {
  E <- a + b
  C <- c + d
  K <- a + c
  lo <- max(0, K - C)
  hi <- min(K, E)
  if (lo == hi) return(c(NA_real_, NA_real_))
  x <- lo:hi
  # Recursive log weights prevent large factorials. Center on x=a.
  r <- x[-1L]
  w <- c(0, cumsum(log(E - r + 1) - log(r) + log(K - r + 1) - log(C - K + r)))
  w <- w - w[a - lo + 1L]
  side <- function(mask) {
    f <- function(logOR) {
      lw <- w + (x - a) * logOR
      z <- exp(lw - max(lw))
      sum(z[mask]) / sum(z) - 0.025
    }
    root <- uniroot(f, c(-60, 60), tol = 1e-12, check.conv = TRUE)$root
    stopifnot(abs(f(root)) < 1e-9)
    exp(root)
  }
  c(if (a == lo) 0 else side(x >= a), if (a == hi) Inf else side(x <= a))
}
contrast <- function(tab, a, b, c, d, wlo, whi, wpass) {
  stopifnot(all(a >= 0 & b >= 0 & c >= 0 & d >= 0), all(a + b > 0 & c + d > 0))
  # Wald reconstruction, including correction of all four cells for a zero.
  seen <- a + c > 0L & b + d > 0L
  adj <- 0.5 * (pmin(a,b,c,d) == 0)
  lr <- log(a + adj) - log(b + adj) - log(c + adj) + log(d + adj)
  hw <- 1.96 * sqrt(1/(a + adj) + 1/(b + adj) + 1/(c + adj) + 1/(d + adj))
  stopifnot(all(abs(log(wlo[seen]) - (lr - hw)[seen]) < 1e-10),
            all(abs(log(whi[seen]) - (lr + hw)[seen]) < 1e-10),
            all(as.logical(wpass) == (seen & a >= 3 & lr > hw)))
  ex <- vapply(seq_along(a), function(i) ci(a[i], b[i], c[i], d[i]), c(0,0))
  # Cross-check the unrounded interval decision independently at OR=1.
  tail <- phyper(a - 1, a + b, c + d, a + c, lower.tail = FALSE)
  exact_ok <- seen & a >= 3L & tail < 0.025
  stopifnot(all(exact_ok == (seen & a >= 3L & ex[1L,] > 1)),
            all(ex[1L,seen] < ex[2L,seen]), all(is.finite(tail)))
  data.frame(tab, a, b, c, d, estimable = as.integer(seen),
             wald_lower95 = wlo, wald_upper95 = whi, wald_pass = as.integer(wpass),
             exact_lower95 = ex[1L,], exact_upper95 = ex[2L,], exact_pass = as.integer(exact_ok))
}

analyze <- function(policy, path) {
  pub <- file.path(path, "published_results")
  rev <- file.path(path, "revision", "results")
  pt <- get_tab(file.path(pub, "pt_specification_results.csv.gz"))
  tags <- paste0("S",0:5)
  stopifnot(setequal(tags, unique(pt$specification_id)),
            !anyDuplicated(pt[,c("specification_id","pt_name")]))
  early <- get_tab(file.path(rev, "early_pt_results.csv"))
  grp <- get_tab(file.path(pub, "frozen_candidate_context_by_specification.csv"))
  stopifnot(nrow(grp) == 204L, sum(grp$context_level == "candidate_domain_union") == 90L)
  # A PT with a < 3 cannot pass either screen. Retain all other PTs, including
  # excluded categories. Retain every group and component, even for a < 3.
  w <- subset(pt, a_exposed_with_pt >= 3L)
  u <- subset(early, a >= 3L)
  eligible <- pt$analysis_stratum[match(u$pt_name, pt$pt_name)]
  stopifnot(!anyNA(eligible), all((eligible == "clinical_ae") == u$primary_scope))
  res <- rbind(
    contrast(data.frame(policy, selection = w$specification_id, pt_name = w$pt_name,
                        analysis_stratum = w$analysis_stratum),
             w$a_exposed_with_pt, w$b_exposed_without_pt, w$c_comparator_with_pt,
             w$d_comparator_without_pt, w$ROR_95CI_lower, w$ROR_95CI_upper, w$signal),
    contrast(data.frame(policy, selection = "Early", pt_name = u$pt_name,
                        analysis_stratum = eligible),
             u$a, u$b, u$c, u$d, u$lower95, u$upper95, u$early_state == "retained")
  )
  res$primary_scope <- as.integer(res$analysis_stratum == "clinical_ae")
  for (method in c("wald","exact")) {
    res[[paste0(method, "_in_list")]] <- res$primary_scope * res[[paste0(method, "_pass")]]
  }
  stopifnot(setequal(subset(res, selection == "Early" & wald_in_list == 1)$pt_name,
                     subset(early, early_in_list == 1)$pt_name))
  group_table <- contrast(
    data.frame(policy, selection = grp$specification_id, candidate_id = grp$candidate_id,
               group_name = grp$candidate_domain, level = grp$context_level,
               component_pts = grp$component_pts),
    grp$a_exposed_with_event, grp$b_exposed_without_event,
    grp$c_comparator_with_event, grp$d_comparator_without_event,
    grp$ROR_95CI_lower, grp$ROR_95CI_upper, grp$positive_descriptor)
  # S0-S5 yield 15 unordered pairs. Also compare the earlier window with S0.
  comparisons <- list()
  status <- list()
  unions <- subset(group_table, level == "candidate_domain_union")
  for (method in c("Wald","Exact")) {
    flags <- res[[paste0(tolower(method), "_in_list")]]
    sets <- lapply(c(tags,"Early"), function(k) res$pt_name[flags == 1 & res$selection == k])
    names(sets) <- c(tags,"Early")
    for (pr in c(list(c("S0","S0")),combn(tags, 2, simplify = FALSE),list(c("S0","Early")))) {
      f <- sets[[pr[1L]]]
      g <- sets[[pr[2L]]]
      shared <- length(intersect(f,g))
      either <- length(union(f,g))
      comparisons[[length(comparisons)+1L]] <- data.frame(
        policy, method, reference = pr[1L], selection = pr[2L], reference_size = length(f),
        list_size = length(g), shared, union = either, lost = length(f) - shared,
        added = length(g) - shared, jaccard = if (either > 0L) shared/either else NA_real_)
    }
    for (k in unique(unions$candidate_id)) {
      one <- subset(unions, candidate_id == k)
      stopifnot(nrow(one) == 6L, setequal(tags, one$selection))
      matched <- one[[paste0(tolower(method), "_pass")]][match(tags, one$selection)]
      status[[length(status) + 1L]] <- data.frame(
        policy, method, candidate_id = k, group_name = one$group_name[1L],
        as.list(setNames(matched,tags)), n_pass = sum(matched))
    }
  }
  list(pt_intervals = res, group_intervals = group_table,
       overlap = do.call(rbind,comparisons), group_screen = do.call(rbind,status))
}

both <- list(analyze("all13","."))
if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory.")
for (k in names(both[[1L]])) {
  dat <- both[[1L]][[k]]
  write_tab(dat, paste0(k,".csv"))
  # Re-read to make sure no terms or numerical details were lost.
  back <- get_tab(file.path(out,paste0(k,".csv")))
  stopifnot(isTRUE(all.equal(back, dat, tolerance = 1e-13, check.attributes = FALSE)))
  cat(k, nrow(dat), "rows verified\n")
}

