# Repeat both interval screens on the same counts in each sample.
# Run from the root of extracted File S1 with base R. No additional packages.
argv <- commandArgs(trailingOnly=TRUE)
arg <- function(key, default=NULL) {
  i <- match(key, argv)
  if (is.na(i)) return(default)
  stopifnot(length(argv) >= i+1)
  argv[i+1]
}
out <- arg("--out")
if (is.null(out) || file.exists(out)) stop("Provide --out NEW_DIRECTORY")
cells <- read.csv(gzfile(arg("--cells", "exact/draw_cells.csv.gz")),
                  na.strings="", stringsAsFactors=FALSE)
ref <- read.csv(file.path(arg("--intervals", "exact/interval_results"), "pt_intervals.csv"),
                na.strings="", stringsAsFactors=FALSE)
stopifnot(all(cells$a>=3), all(cells$c>=0), all(cells$draw %in% 1:1000),
          !anyDuplicated(cells[c("policy","draw","pt_name")]),
          setequal(unique(cells$policy), "all13"))
summaries <- draws <- list()
for (pol in "all13") {
  prefix <- "revision"
  obs <- read.csv(file.path(prefix,"results","observed_sets.csv"))
  prev <- read.csv(file.path(prefix,"results","downsampling_draws.csv"))
  E <- obs$exposed[obs$selection=="S4"]
  C <- obs$comparator[obs$selection=="S4"]
  tab <- subset(cells,policy==pol)
  stopifnot(all(tab$a<=E), all(tab$c<=C), all(tabulate(tab$draw,1000)>0))
  a <- tab$a
  b <- E-a
  c0 <- tab$c
  d <- C-c0
  add <- 0.5*as.numeric(b==0 | c0==0 | d==0)
  lror <- log(a+add) + log(d+add) - log(b+add) - log(c0+add)
  se <- sqrt(1/(a+add)+1/(b+add)+1/(c0+add)+1/(d+add))
  tab$Wald <- lror-1.96*se > 0
  # Inversion of the upper tail, including the observed count, at the null OR.
  # The .025 cutoff is for the lower endpoint of the central two-sided 95% CI.
  tab$Exact <- phyper(a-1, E, C, a+c0, lower.tail=FALSE) < 0.025
  for (meth in c("Wald","Exact")) {
    scope <- ref[ref$policy==pol & ref[[paste0(tolower(meth),"_in_list")]]==1,]
    s0 <- scope$pt_name[scope$selection=="S0"]
    s4 <- scope$pt_name[scope$selection=="S4"]
    k <- length(intersect(s0,s4))
    u <- length(union(s0,s4))
    terms <- tab[tab[[meth]],]
    size <- tabulate(terms$draw,1000)
    shared <- tabulate(terms$draw[terms$pt_name %in% s0],1000)
    union_n <- size+length(s0)-shared
    j <- shared/union_n
    gap <- shared*u-union_n*k
    dat <- data.frame(policy=pol,method=meth,draw=1:1000,list_size=size,
                      shared=shared,union=union_n,jaccard=j,lost=length(s0)-shared,
                      added=size-shared,below_S4=as.integer(gap<0),tied_S4=as.integer(gap==0))
    if (meth=="Wald") {
      for (col in setdiff(names(dat),c("policy","method","jaccard"))) {
        stopifnot(all(dat[[col]]==prev[[col]]))
      }
      stopifnot(max(abs(prev$jaccard-j)) < 1e-14)
    }
    q <- quantile(j,c(.025,.25,.5,.75,.975),type=7,names=FALSE)
    qs <- quantile(size,c(.25,.5,.75),type=7,names=FALSE)
    key <- paste(pol,meth)
    draws[[key]] <- dat
    summaries[[key]] <- data.frame(policy=pol,method=meth,exposed=E,comparator=C,
      reference_size=length(s0),observed_size=length(s4),shared=k,union=u,jaccard=k/u,
      draws=length(j),below=sum(gap<0),tied=sum(gap==0),p025=q[1],p25=q[2],median=q[3],
      p75=q[4],p975=q[5],size_p25=qs[1],size_median=qs[2],size_p75=qs[3])
  }
}
stopifnot(dir.create(out,recursive=TRUE))
write.csv(do.call(rbind,draws),file.path(out,"paired.csv"),row.names=FALSE)
write.csv(do.call(rbind,summaries),file.path(out,"summary.csv"),row.names=FALSE)
print(do.call(rbind,summaries))

