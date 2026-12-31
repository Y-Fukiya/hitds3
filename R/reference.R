# Slow, plain R version of the Rust loop. It exists to check the Rust code and
# uses survival::coxph for every model.

match_r <- function(treat, lps, key, width, order) {
  t1 <- which(treat == 1); free <- which(treat == 0)
  t1 <- t1[switch(order, random = order(key[t1]), largest = order(-lps[t1], key[t1]),
                  smallest = order(lps[t1], key[t1]))]
  pair <- integer(length(treat)); k <- 0L
  for (i in t1) {
    if (!length(free)) break
    dd <- abs(lps[free] - lps[i]); d <- min(dd)
    if (d <= width) {
      s <- which(dd == d); s <- s[which.min(key[free[s]])]
      k <- k + 1L; pair[c(i, free[s])] <- k; free <- free[-s]
    }
  }
  pair
}

cox_r <- function(time, ev, x, w = NULL, cluster = NULL) {
  if (length(unique(x[ev == 1])) < 2L) return(rep(NA_real_, 3L))
  d <- data.frame(time, ev, x, w = if (is.null(w)) 1 else w)
  d$cl <- if (is.null(cluster)) seq_along(time) else cluster
  f <- tryCatch(coxph(Surv(time, ev) ~ x, data = d, weights = w, cluster = cl, ties = "efron",
                      control = coxph.control(eps = 1e-11, toler.chol = 1e-13, iter.max = 50)), error = function(e) NULL)
  # A coefficient this large means the likelihood has no maximum
  if (is.null(f) || !is.finite(f$coefficients) || abs(f$coefficients) > 20) return(rep(NA_real_, 3L))
  c(f$coefficients[[1]], sqrt(f$naive.var[1]), sqrt(f$var[1]))
}

smd_r <- function(X, a, w) {
  one <- function(x) {
    g <- lapply(0:1, function(k) { u <- w[a == k]; z <- x[a == k]; m <- sum(u * z) / sum(u); c(m, sum(u * (z - m)^2) / sum(u)) })
    v <- (g[[1]][2] + g[[2]][2]) / 2; gap <- abs(g[[2]][1] - g[[1]][1]); noise <- 1e-12 * max(abs(g[[1]][1]), abs(g[[2]][1]))
    if (is.na(gap)) NA_real_ else if (v > noise^2) gap / sqrt(v) else if (gap > noise) Inf else 0
  }
  max(0, apply(X, 2L, one))
}

first_r <- function(pair, tm, ev, a) {
  k <- c(0, 0)
  for (p in seq_len(max(pair, 0))) {
    i <- which(pair == p & a == 1); j <- which(pair == p & a == 0)
    if (ev[i] && ev[j] && tm[i] == tm[j]) next
    u <- min(tm[c(i, j)])
    k <- k + c(ev[i] == 1 && tm[i] == u, ev[j] == 1 && tm[j] == u)
  }
  k
}

screen_one_r <- function(j, cohort, o, ps, key, caliper, match_order, trim, trim_q, ps_model) {
  rng <- function(p) seq_len(p[j + 1L] - p[j]) + p[j]
  ev <- rep(0, nrow(cohort)); tm <- as.double(cohort$fu); keep <- rep(TRUE, nrow(cohort))
  k <- rng(o$ev_ptr); ev[o$ev_id[k] + 1L] <- 1; tm[o$ev_id[k] + 1L] <- o$ev_time[k]
  keep[o$pv_id[rng(o$pv_ptr)] + 1L] <- FALSE
  a <- cohort$treat[keep]; ev <- ev[keep]; tm <- tm[keep]; l <- ps$lps[keep]; p <- ps$ps[keep]
  X <- ps$X[keep, , drop = FALSE]
  smd <- function(w) smd_r(X, a, w)
  if (sum(a == 1) < 2L || sum(a == 0) < 2L)
    return(c(sum(a == 1), sum(a == 0), rep(NA_real_, length(SCREEN_COLS) - 10L), sum(ev), rep(NA_real_, 7L)))
  if (ps_model == "refit") {
    f <- suppressWarnings(glm.fit(cbind(1, X), a, family = binomial(), control = list(epsilon = 1e-13, maxit = 60)))
    l <- round(as.vector(f$linear.predictors), 9) + 0; p <- plogis(l)
  }
  tal <- function(s, w = rep(1, length(a))) c(sum((w * ev)[s & a == 1]), sum((w * ev)[s & a == 0]),
                                              sum((w * tm)[s & a == 1]), sum((w * tm)[s & a == 0]))
  width <- if (is.finite(caliper)) caliper * sqrt((var(l[a == 1]) + var(l[a == 0])) / 2) else Inf
  pr <- match_r(a, l, key[keep], width, match_order)
  m <- pr > 0
  psm <- c(max(pr), tal(m), cox_r(tm[m], ev[m], a[m], cluster = pr[m]), smd(as.double(m)))
  w <- ifelse(a == 1, mean(a) / p, mean(1 - a) / (1 - p))
  q <- quantile(w, trim_q, names = FALSE)
  s <- rep(TRUE, length(a))
  if (trim == "truncate") w <- pmin(pmax(w, q[1]), q[2])
  if (trim == "drop") { s <- w >= q[1] & w <= q[2] }
  ipt <- c(tal(s), tal(s, w), cox_r(tm[s], ev[s], a[s], w = w[s]), smd(w * s))
  c(sum(a == 1), sum(a == 0), psm, ipt, cox_r(tm, ev, a), smd(rep(1, length(a))), sum(ev), km_r(tm, ev),
    tal(rep(TRUE, length(a))), first_r(pr, tm, ev, a))
}

km_r <- function(tm, ev) {
  s <- 1
  for (u in sort(unique(tm[ev == 1]))) {
    at <- sum(tm >= u)
    if (at < 0.1 * length(tm)) break
    s <- s * (1 - sum(tm == u & ev == 1) / at)
  }
  1 - s
}
