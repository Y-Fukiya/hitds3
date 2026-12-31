#' Normalize ICD-10-CM codes to four characters
#'
#' "b37.31" and "B3731" both become "B37.3". Three-character codes stay as they are.
#' @param code Character vector of ICD-10-CM codes.
#' @return Character vector.
#' @export
normalize_icd10 <- function(code) {
  s <- substr(gsub("[^A-Z0-9]", "", toupper(as.character(code))), 1L, 4L)
  ifelse(nchar(s) > 3L, paste0(substr(s, 1L, 3L), ".", substr(s, 4L, 4L)), s)
}

# Whole days since 1970-01-01. Date-times keep their own calendar day (as.Date()
# would go through UTC, which moves midnight in Japan to the day before).
days <- function(x, what = "date") {
  if (inherits(x, "POSIXt")) {
    tz <- attr(as.POSIXct(x), "tzone")
    return(as.integer(as.Date(format(x, "%Y-%m-%d", tz = if (length(tz)) tz[1] else ""))))
  }
  if (inherits(x, "Date")) return(as.integer(floor(as.numeric(x))))
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x) && all(is.na(x))) return(rep(NA_integer_, length(x)))
  if (!is.character(x)) stop(what, " must be a date, not ", class(x)[1], call. = FALSE)
  x <- trimws(x); x[x == ""] <- NA
  u <- unique(x)
  # as.Date() alone reads "31-12-2019" as year 31 and ignores trailing text
  d <- as.Date(ifelse(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}($|[ T][0-9:.,+Zz -]*$)", u), substr(u, 1L, 10L), NA), format = "%Y-%m-%d")
  if (any(bad <- is.na(d) & !is.na(u)))
    stop(what, " has values that are not valid YYYY-MM-DD dates, e.g. '", u[bad][1], "'", call. = FALSE)
  as.integer(d)[match(x, u)]
}

# Text of codes and ids; as.character(4000000) would give "4e+06"
text <- function(x) {
  if (inherits(x, "integer64")) return(norm_id(x))
  if (!is.numeric(x)) return(as.character(x))
  whole <- is.finite(x) & x == round(x)
  if (any(big <- whole & abs(x) > 2^53))
    stop("Numbers above 2^53 are not exact as ordinary numbers (e.g. ", format(x[big][1], digits = 17),
         "): use text or integer64", call. = FALSE)
  out <- as.character(x)
  out[whole] <- formatC(x[whole], format = "f", digits = 0)
  out
}

norm_id <- function(x) {
  if (inherits(x, "integer64")) {
    if (!requireNamespace("bit64", quietly = TRUE)) stop("integer64 ids need the bit64 package", call. = FALSE)
    return(bit64::as.character.integer64(x))
  }
  if (is.factor(x)) return(as.character(x))
  if (is.numeric(x)) { text(x); return(as.numeric(x)) }     # text() refuses ids that are not exact
  x
}

# Copy only the needed columns, so extra columns can never mask arguments.
take <- function(d, cols, nm) {
  if (length(m <- setdiff(cols, names(d)))) stop(nm, " lacks column(s): ", paste(m, collapse = ", "), call. = FALSE)
  out <- lapply(cols, function(v) d[[v]]); names(out) <- cols
  out$id <- norm_id(out$id)
  if ("date" %in% cols) { out$day <- days(out$date, paste0(nm, "$date")); out$date <- NULL }
  if ("class" %in% cols) out$class <- as.character(out$class)
  if ("code" %in% cols) out$code <- text(out$code)
  out <- as.data.table(out)
  bad <- is.na(out$id) | (if (is.null(out$day)) FALSE else is.na(out$day))
  if (any(bad)) {
    if (nm == "patients") stop("patients$id has missing values", call. = FALSE)
    warning(nm, ": dropped ", sum(bad), " row(s) with a missing id or date", call. = FALSE)
    out <- out[!bad]
  }
  out
}

# The form in which distinct codes are used; NA for codes to drop
map_codes <- function(u, code_system, has_vocabulary) {
  if (code_system == "icd10cm" && !has_vocabulary && any(grepl("^[0-9]{3}(\\.|$|[0-9]{1,2}$)", u)))
    warning("dx seems to contain ICD-9 codes. ICD-9 E-codes without a dot (E8781) would be read as ICD-10: ",
            "add a vocabulary column. If these are concept ids, use code_system = \"none\"", call. = FALSE)
  v <- if (code_system == "icd10cm") normalize_icd10(u) else trimws(u)
  v[!is.na(v) & v == ""] <- NA
  # ICD-10-CM has its dot after three characters; E878.1 is ICD-9
  if (code_system == "icd10cm") v[!is.na(u) & grepl("^[^.]{4,}\\.", trimws(u))] <- NA
  if (code_system == "icd10cm") v[!is.na(v) & !grepl("^[A-Z][0-9][0-9A-Z]", v)] <- NA
  v
}

take_dx <- function(dx, code_system) {
  if (code_system == "icd10cm" && "vocabulary" %in% names(dx)) {
    ok <- dx[["vocabulary"]] %in% "ICD10CM"
    if (any(!ok)) warning("dx: dropped ", sum(!ok), " row(s) whose vocabulary is not ICD10CM", call. = FALSE)
    dx <- as.data.frame(dx)[ok, , drop = FALSE]
  }
  d <- take(dx, c("id", "date", "code"), "dx")
  u <- unique(d$code)
  v <- map_codes(u, code_system, "vocabulary" %in% names(dx))
  d[, code := v[match(d$code, u)]]
  if (n <- sum(is.na(d$code))) {
    warning("dx: dropped ", n, " row(s) with a blank or non-", code_system, " code", call. = FALSE)
    d <- d[!is.na(code)]
  }
  d
}

same_type <- function(...) {
  k <- vapply(list(...), function(z) is.character(z$id), NA)
  if (length(unique(k)) > 1L) stop("id is text in some tables and numeric in others", call. = FALSE)
}

#' Step 1: new-user, active-comparator cohort
#'
#' Index is the first study-class prescription in the study window with none in
#' the washout window before it. Follow-up is intention-to-treat and ends at death,
#' last encounter or study end. The defaults are the paper's type 2 diabetes rules;
#' change `include_dx`, `exclude_dx` and `exclude_dx_rx` for other questions.
#'
#' Patients starting both classes on one day, and patients with no follow-up after
#' index, are removed. Ending follow-up at the last encounter biases hazard ratios when one
#' arm visits more often, because the outcome itself makes an encounter. Where the data have
#' a known end of observation (enrolment, OMOP observation periods), give that as the last
#' encounter instead.
#'
#'  Counts are in the `attrition` attribute.
#'
#' @param patients An [ehr_db()] or [omop_db()] object holding all four tables (then leave
#'   out `rx`, `dx` and `encounters`), or a table with id, birth_date, sex, death_date (NA or blank if
#'   alive). Other columns (race, smoking, ...) are carried along.
#' @param rx Table with id, date, class (drug class label).
#' @param dx Table with id, date, code. With an optional `vocabulary` column, only
#'   "ICD10CM" rows are used when `code_system` is "icd10cm". ICD-9 E-codes look like
#'   ICD-10 codes, so remove them or give that column.
#' @param encounters Table with id, date. With a further column `end_date`, rows are periods of
#'   continuous observation instead: the period that contains the index date must start at
#'   least `washout` days before it, and follow-up ends with that period.
#' @param treated,comparator Class labels in `rx`.
#' @param study_start,study_end Study window.
#' @param washout Days; also the history needed before index.
#' @param covariate_days Covariate window in days before index; `Inf` for all history. The
#'   paper uses the washout window. `exclude_dx_rx` drugs always use the washout window.
#' @param min_age Youngest age at index, in completed years.
#' @param covariate_dx Named character vector: regex on codes, looked up in the covariate window.
#' @param covariate_rx Named character vector: class label, same window.
#' @param code_system "icd10cm" cuts codes to four characters; "none" uses them as given
#'   (SNOMED, OMOP concept ids).
#' @param include_dx Regexes; each needs a match on or before index. NULL for none.
#' @param exclude_dx Regexes; any match on or before index excludes. NULL for none.
#' @param exclude_dx_rx List of c(dx = regex, rx = class); excludes patients with the
#'   diagnosis on or before index and the drug in the washout window. NULL for none.
#' @param include_any_time TRUE lets `include_dx` match after index too, which uses
#'   future information.
#' @param covariate_index_day TRUE also counts index-day records as baseline. The paper
#'   says before the index date.
#' @return data.table, one row per eligible patient.
#' @export
build_cohort <- function(patients, rx, dx, encounters,
                         treated = "SGLT2i",
                         comparator = c("DPP4i", "GLP1RA", "SU", "TZD", "AGI", "Glinide"),
                         study_start = "2016-01-01", study_end = "2023-06-30",
                         washout = 365L, min_age = 18,
                         covariate_dx = NULL, covariate_rx = NULL,
                         code_system = c("icd10cm", "none"),
                         include_dx = c(t2d = "^E11"),
                         exclude_dx = c(gdm = "^O24", esrd = "^N18\\.6"),
                         exclude_dx_rx = list(t1d = c(dx = "^E10", rx = "Insulin")),
                         include_any_time = FALSE, covariate_index_day = FALSE,
                         covariate_days = washout) {
  code_system <- match.arg(code_system)
  named <- function(z, nm) if (length(z) && (is.null(names(z)) || anyNA(names(z)) || any(names(z) == "")))
    stop(nm, " needs a name for every element", call. = FALSE)
  named(covariate_dx, "covariate_dx"); named(covariate_rx, "covariate_rx")
  if (is_db(patients)) {
    if (!missing(rx) || !missing(dx) || !missing(encounters)) stop("rx, dx and encounters come with the database object", call. = FALSE)
    z <- db_reduce(patients, c(treated, comparator), c(covariate_rx, unlist(lapply(exclude_dx_rx, `[[`, "rx"))),
                   c(include_dx, exclude_dx, covariate_dx, unlist(lapply(exclude_dx_rx, `[[`, "dx"))), code_system)
    patients <- z$patients; rx <- z$rx; dx <- z$dx; encounters <- z$encounters
  }
  one_number <- function(z, nm) if (length(z) != 1L || !is.numeric(z) || is.na(z) || z < 0) stop(nm, " must be one number, 0 or more", call. = FALSE)
  one_number(washout, "washout"); one_number(min_age, "min_age"); one_number(covariate_days, "covariate_days")
  chosen <- c(if (!missing(treated)) treated, if (!missing(comparator)) comparator)
  s0 <- days(study_start); s1 <- days(study_end)
  if (length(intersect(treated, comparator))) stop("A class is in both treated and comparator", call. = FALSE)
  pt <- take(patients, c("id", "birth_date", "sex", "death_date"), "patients")
  if (anyDuplicated(pt$id)) stop("patients$id must be unique", call. = FALSE)
  reserved <- c("id", "birth_date", "sex", "death_date", "index", "treat", "age", "fu", names(covariate_dx), names(covariate_rx))
  extra <- setdiff(names(patients), names(pt))
  if (length(m <- intersect(extra, reserved)) || anyDuplicated(reserved))
    stop("Rename these columns or covariates, they clash: ",
         paste(c(m, reserved[duplicated(reserved)]), collapse = ", "), call. = FALSE)
  born <- days(pt$birth_date, "patients$birth_date"); died <- days(pt$death_date, "patients$death_date")
  if (anyNA(born)) stop("patients$birth_date has missing values", call. = FALSE)
  for (v in extra) set(pt, j = v, value = patients[[v]])
  r <- take(rx, c("id", "date", "class"), "rx")
  d <- take_dx(dx, code_system)
  spell <- "end_date" %in% names(encounters)
  en <- take(encounters, c("id", "date"), "encounters")
  if (spell) {
    z <- encounters[["end_date"]]; if (length(z) != nrow(en)) z <- z[!is.na(norm_id(encounters$id)) & !is.na(days(encounters$date))]
    en$end <- days(z, "encounters$end_date")
    if (anyNA(en$end) || any(en$end < en$day)) stop("encounters$end_date is missing or before date in some rows", call. = FALSE)
  }
  same_type(pt, r, d, en)

  # First study-class prescription with none in the washout window before it
  if (length(m <- setdiff(chosen, r$class))) warning("No prescription has class ", paste(m, collapse = ", "), call. = FALSE)
  g <- r[r$class %in% c(treated, comparator)]
  if (!nrow(g)) stop("rx has no row with a treated or comparator class", call. = FALSE)
  g <- data.table(id = g$id, day = g$day, trt = as.integer(g$class %in% treated))
  g <- g[, .(trt = max(trt), both = max(trt) != min(trt)), by = .(id, day)]
  setorder(g, id, day)
  g[, prev := shift(day), by = id]
  g <- g[day >= s0 & day <= s1 & (is.na(prev) | day - prev > washout)]
  g <- unique(g, by = "id")
  att <- c(new_users = nrow(g))
  step <- function(ok, nm) { g <<- g[ok]; att[nm] <<- nrow(g) }
  step(!g$both, "single_class_start")
  k <- match(g$id, pt$id)
  step(!is.na(k), "in_patients")
  k <- match(g$id, pt$id)
  # Completed years, by calendar
  b <- as.POSIXlt(as.Date(born[k], origin = "1970-01-01")); i <- as.POSIXlt(as.Date(g$day, origin = "1970-01-01"))
  yrs <- i$year - b$year - (i$mon * 100 + i$mday < b$mon * 100 + b$mday)
  step(yrs >= min_age, "adult")

  d <- d[id %in% g$id]; d[, index := g$day[match(id, g$id)]]
  r <- r[id %in% g$id]; r[, index := g$day[match(id, g$id)]]
  r <- r[day <= index]
  has <- function(re, any_time = FALSE) d$id[grepl(re, d$code) & (any_time | d$day <= d$index)]
  for (nm in seq_along(include_dx))
    step(g$id %in% has(include_dx[[nm]], include_any_time), paste0("has_", c(names(include_dx)[nm], nm)[1]))
  out <- unlist(lapply(exclude_dx, has))
  for (z in exclude_dx_rx) out <- c(out, intersect(has(z[["dx"]]), r$id[r$class %in% z[["rx"]] & r$day >= r$index - washout]))
  for (k in seq_along(exclude_dx_rx)) if (!any((m <- exclude_dx_rx[[k]][["rx"]]) %in% r$class))
    warning("exclude_dx_rx '", c(names(exclude_dx_rx)[k], k)[1], "': no cohort patient has a prescription of class ", paste(m, collapse = ", "),
            " up to index, so the rule removes nobody", call. = FALSE)
  step(!g$id %in% out, "not_excluded")
  if (spell) {
    ix <- g$day[match(en$id, g$id)]
    en <- en[which(day <= ix & end >= ix)]
    en <- if (nrow(en)) en[, .(first = min(day), last = max(end)), by = id] else data.table(id = en$id, first = integer(), last = integer())
  } else {
    en <- if (nrow(en)) en[, .(first = min(day), last = max(day)), by = id] else data.table(id = en$id, first = integer(), last = integer())
  }
  k <- match(g$id, en$id)
  step(!is.na(k) & en$first[k] <= g$day - washout, "history_before_index")
  k <- match(g$id, pt$id); m <- match(g$id, en$id)
  fu <- pmin(died[k], en$last[m], s1, na.rm = TRUE) - g$day
  ok <- fu > 0L
  row <- k[ok]
  if (any(w <- (g$day[ok] - born[row]) / 365.25 > 120))
    warning(sum(w), " patient(s) older than 120 at index: check birth_date", call. = FALSE)
  co <- as.data.table(lapply(pt, `[`, row))      # no lookups inside `[.data.table`: any column name is safe
  set(co, j = "index", value = g$day[ok])
  set(co, j = "treat", value = g$trt[ok])
  set(co, j = "fu", value = fu[ok])
  set(co, j = "age", value = (g$day[ok] - born[row]) / 365.25)
  att["followed"] <- nrow(co)

  last <- if (covariate_index_day) 0L else 1L
  bd <- d[day <= index - last & day >= index - covariate_days]
  br <- r[day <= index - last & day >= index - covariate_days]
  add <- function(defs, hit) for (nm in names(defs)) {
    v <- as.integer(co$id %in% hit(defs[[nm]]))
    if (!any(v) && nrow(co)) warning("Covariate '", nm, "' (", defs[[nm]], ") matches nobody", call. = FALSE)
    set(co, j = nm, value = v)
  }
  add(covariate_dx, function(re) bd$id[grepl(re, bd$code)])
  add(covariate_rx, function(cl) br$id[br$class %in% cl])
  ord <- order(co$id, method = "radix")
  co <- co[ord]
  setattr(co, "attrition", att)
  setattr(co, "code_system", code_system)
  co[]
}

#' Start follow-up later or end it earlier
#'
#' For sensitivity analyses. Call it between [build_cohort()] and [build_outcomes()].
#' @param cohort Result of [build_cohort()]. It is not changed.
#' @param lag Days after index at which follow-up starts. Patients no longer followed by then
#'   leave the cohort, and an outcome first seen up to then counts as prevalent. Covariates
#'   still describe the time before the original index date. Both arms must survive and stay
#'   under observation through the lag, so a lag can itself select patients.
#' @param max_followup Longest follow-up in days, counted from its start.
#' @return A cohort whose `index` is the start of follow-up.
#' @export
limit_followup <- function(cohort, lag = 0, max_followup = Inf) {
  if (length(lag) != 1L || !is.numeric(lag) || is.na(lag) || lag < 0 || lag != round(lag)) stop("lag must be a whole number of days, 0 or more", call. = FALSE)
  if (length(max_followup) != 1L || !is.numeric(max_followup) || is.na(max_followup) || max_followup < 1) stop("max_followup must be 1 or more", call. = FALSE)
  at <- attributes(cohort)
  out <- copy(as.data.table(cohort))
  fu <- pmin(out$fu - lag, max_followup)
  set(out, j = "index", value = as.integer(out$index + lag))
  set(out, j = "fu", value = fu)
  out <- out[which(fu > 0)]
  if (!is.null(at$attrition)) setattr(out, "attrition", c(at$attrition, if (lag > 0) c(followed_after_lag = nrow(out))))
  setattr(out, "code_system", at$code_system)
  out[]
}

#' Incident and prevalent sets per outcome, stored sparsely
#'
#' @param dx As in [build_cohort()], or an [ehr_db()] or [omop_db()] object.
#' @param cohort Result of [build_cohort()].
#' @param min_events Fewest crude post-index events, counted before prevalent
#'   cases are removed (10 in the paper's INPC run).
#' @param exclude Regex of codes to drop. By default the whole chapters S, T and V to Z for
#'   ICD-10-CM (injuries, external causes, contact with health services) and nothing otherwise.
#' @param always Codes kept whatever their count and whatever `exclude` says, e.g. negative controls.
#' @param sex_specific Optional named list: a value of `cohort$sex` = regex of codes that
#'   only that sex can have, e.g. `list(F = "^(N7[0-7]|N8|N9[0-8]|O)", M = "^N4")`. Everyone
#'   else, unknown sex included, leaves those risk sets. Without it the other sex stays in the denominator and
#'   dilutes rates; the paper does not mention a restriction.
#' @param code_system As in [build_cohort()]; taken from `cohort` by default.
#' @return `hitds3_outcomes` object. It remembers the patient order of `cohort`.
#' @export
build_outcomes <- function(dx, cohort, min_events = 10L, exclude = NULL, always = NULL,
                           sex_specific = NULL, code_system = NULL) {
  if (is.null(code_system)) code_system <- attr(cohort, "code_system")
  if (is.null(code_system)) code_system <- "icd10cm"
  code_system <- match.arg(code_system, c("icd10cm", "none"))
  if (is.null(exclude) && code_system == "icd10cm") exclude <- "^[STV-Z]"
  if (anyDuplicated(cohort$id)) stop("cohort$id must be unique", call. = FALSE)
  always <- unique(norm_codes(always, code_system))
  if (is_db(dx)) {
    z <- db_outcomes(dx, cohort, code_system, exclude, always); inc <- z$inc; prev <- z$prev
  } else {
    d <- take_dx(dx, code_system)
    same_type(list(id = norm_id(cohort$id)), d)
    k <- match(d$id, norm_id(cohort$id))
    d <- d[, .(code, pid = k - 1L, time = day - cohort$index[k], fu = cohort$fu[k])][!is.na(pid)]
    if (length(exclude)) d <- d[!grepl(exclude, code) | code %in% always]
    prev <- unique(d[time <= 0, .(code, pid)])
    inc <- d[time > 0 & time <= fu]
    inc <- if (nrow(inc)) inc[, .(time = as.double(min(time))), by = .(code, pid)]
  }
  if (!NROW(inc)) stop("No diagnosis falls inside follow-up", call. = FALSE)
  n <- inc[, .N, by = code]
  if (length(m <- setdiff(always, n$code)))
    warning(length(m), " code(s) in `always` have no events: ", paste(utils::head(m, 5), collapse = ", "), call. = FALSE)
  keep <- sort(union(n[N >= min_events, code], intersect(always, n$code)), method = "radix")
  for (v in names(sex_specific)) {
    if (!v %in% cohort$sex) stop("cohort$sex has no '", v, "'", call. = FALSE)
    hit <- keep[grepl(sex_specific[[v]], keep)]
    out <- which(!cohort$sex %in% v) - 1L
    prev <- unique(rbind(prev, data.table(code = rep(hit, each = length(out)), pid = rep(out, length(hit)))))
  }
  pack <- function(z) {
    z <- z[code %in% keep]
    z[, j := match(code, keep)]
    setorder(z, j, pid)
    list(ptr = c(0L, cumsum(tabulate(z$j, length(keep)))), z = z)
  }
  a <- pack(inc); b <- pack(prev)
  structure(list(code = keep, id = norm_id(cohort$id), code_system = code_system, n_screened = nrow(n),
                 ev_ptr = as.integer(a$ptr), ev_id = a$z$pid, ev_time = a$z$time,
                 pv_ptr = as.integer(b$ptr), pv_id = b$z$pid), class = "hitds3_outcomes")
}

norm_codes <- function(x, code_system) if (is.null(x)) character() else
  if (code_system == "icd10cm") normalize_icd10(x) else trimws(text(x))

check_classes <- function(drug_classes) {
  if (!is.list(drug_classes) || !length(drug_classes) || is.null(names(drug_classes)) || any(names(drug_classes) == "") || anyDuplicated(names(drug_classes)))
    stop("drug_classes must be a list with one distinct name per class", call. = FALSE)
}

#' Turn OMOP CDM tables into the four input tables
#'
#' @param person,drug_exposure,condition_occurrence OMOP CDM 5.x tables as data
#'   frames. Column names may be in either case.
#' @param drug_classes Named list: class label = drug concept ids.
#' @param observation_period,visit_occurrence At least one. Observation periods, if given,
#'   decide history and follow-up: the period containing the index date counts. Otherwise the
#'   first visit start and the last visit end do.
#' @param death Optional DEATH table.
#' @param concept_ancestor Optional; expands `drug_classes` to descendants.
#' @param code "concept" uses condition_concept_id (use `code_system = "none"` afterwards).
#'   "source" looks condition_source_concept_id up in `concept` for its code and vocabulary;
#'   condition_source_value, the text as recorded, is not read. Rows without such a concept
#'   are dropped with a warning in [build_cohort()].
#' @param concept CONCEPT table, for `code = "source"`.
#' @return List with patients, rx, dx, encounters for [build_cohort()].
#' @export
from_omop <- function(person, drug_exposure, condition_occurrence, drug_classes,
                      observation_period = NULL, visit_occurrence = NULL, death = NULL,
                      concept_ancestor = NULL, code = c("concept", "source"), concept = NULL) {
  code <- match.arg(code)
  g <- function(d, v) {
    k <- match(v, tolower(names(d)))
    if (is.na(k)) stop("OMOP table lacks ", v, call. = FALSE)
    d[[k]]
  }
  num <- function(x) as.numeric(norm_id(x))            # integer64 needs care
  pid <- norm_id(g(person, "person_id"))
  ymd <- lapply(c("year_of_birth", "month_of_birth", "day_of_birth"), function(v) as.integer(num(g(person, v))))
  ymd[[2]][is.na(ymd[[2]])] <- 7L; ymd[[3]][is.na(ymd[[3]])] <- 1L
  born <- as.Date(ifelse(is.na(ymd[[1]]), NA, sprintf("%04d-%02d-%02d", ymd[[1]], ymd[[2]], ymd[[3]])), format = "%Y-%m-%d")
  if (anyNA(born)) stop("PERSON has no valid birth date for ", sum(is.na(born)), " person(s), e.g. person_id ",
                        pid[is.na(born)][1], call. = FALSE)
  patients <- data.table(id = pid, birth_date = born,
    sex = unname(c("8507" = "M", "8532" = "F")[text(g(person, "gender_concept_id"))]),
    race = text(g(person, "race_concept_id")), death_date = as.Date(NA))
  patients[is.na(sex), sex := "U"]
  if (!is.null(death)) {
    z <- data.table(id = norm_id(g(death, "person_id")), day = days(g(death, "death_date")))
    z <- z[!is.na(day)]; setorder(z, day)               # earliest date if recorded twice
    patients[, death_date := as.Date(z$day[match(id, z$id)], origin = "1970-01-01")]
  }
  check_classes(drug_classes)
  map <- rbindlist(lapply(names(drug_classes), function(k) data.table(class = k, cid = text(drug_classes[[k]]))))
  if (!is.null(concept_ancestor)) {
    a <- text(g(concept_ancestor, "ancestor_concept_id"))
    map <- rbind(map, rbindlist(lapply(names(drug_classes), function(k) data.table(class = k,
      cid = text(g(concept_ancestor, "descendant_concept_id"))[a %in% text(drug_classes[[k]])]))))
  }
  map <- unique(map)
  if (nrow(map) && anyDuplicated(map$cid))
    warning(sum(duplicated(map$cid)), " drug concept(s) belong to more than one class", call. = FALSE)
  rx <- data.table(id = norm_id(g(drug_exposure, "person_id")), date = as.Date(days(g(drug_exposure, "drug_exposure_start_date")), origin = "1970-01-01"),
                   cid = text(g(drug_exposure, "drug_concept_id")))
  rx <- merge(rx, map, by = "cid", allow.cartesian = TRUE)[, .(id, date, class)]
  if (length(m <- setdiff(names(drug_classes), rx$class)))
    warning("No drug exposure matches class ", paste(m, collapse = ", "), call. = FALSE)
  dx <- data.table(id = norm_id(g(condition_occurrence, "person_id")),
                   date = as.Date(days(g(condition_occurrence, "condition_start_date")), origin = "1970-01-01"))
  if (code == "concept") {
    v <- text(g(condition_occurrence, "condition_concept_id")); v[v == "0"] <- NA
    dx[, code := v]; dx <- dx[!is.na(code)]
  } else {
    if (is.null(concept)) stop("code = \"source\" needs the CONCEPT table", call. = FALSE)
    k <- match(text(g(condition_occurrence, "condition_source_concept_id")), text(g(concept, "concept_id")))
    dx[, `:=`(code = text(g(concept, "concept_code"))[k], vocabulary = as.character(g(concept, "vocabulary_id"))[k])]
  }
  span <- function(d, a, b) data.table(id = rep(norm_id(g(d, "person_id")), 2),
    date = as.Date(c(days(g(d, a)), days(g(d, b))), origin = "1970-01-01"))
  en <- if (!is.null(observation_period)) data.table(id = norm_id(g(observation_period, "person_id")),
      date = as.Date(days(g(observation_period, "observation_period_start_date")), origin = "1970-01-01"),
      end_date = as.Date(days(g(observation_period, "observation_period_end_date")), origin = "1970-01-01"))
    else if (!is.null(visit_occurrence)) span(visit_occurrence, "visit_start_date", "visit_end_date")[!is.na(date)]
    else stop("Give observation_period or visit_occurrence", call. = FALSE)
  list(patients = patients, rx = rx, dx = dx, encounters = unique(en))
}
