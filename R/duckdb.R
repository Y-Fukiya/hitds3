#' Keep the event tables in DuckDB
#'
#' Pass the result to [build_cohort()] and [build_outcomes()] in place of the tables.
#' DuckDB then does the filtering and grouping, and only rows about people who started a
#' study drug reach R. Rules about codes, windows and eligibility run in the same R code as
#' for tables in memory, so both ways give the same result; patient ids come back as text.
#'
#' Ids must be whole numbers or text; dates DATE, TIMESTAMP or YYYY-MM-DD text; codes text or
#' whole numbers. Databases DuckDB can attach (PostgreSQL, MySQL, SQLite) work the same way.
#'
#' @param con Open DuckDB connection (package duckdb). Only temporary tables are written.
#' @param patients,rx,dx,encounters Each a table name, a path to a .parquet or .csv file,
#'   or a SELECT statement, with the columns listed in [build_cohort()].
#' @return `hitds3_db` object, valid while `con` is open.
#' @export
ehr_db <- function(con, patients, rx, dx, encounters) {
  if (!requireNamespace("DBI", quietly = TRUE) || !requireNamespace("duckdb", quietly = TRUE))
    stop("ehr_db() needs the DBI and duckdb packages", call. = FALSE)
  if (!inherits(con, "duckdb_connection")) stop("con must be a DuckDB connection", call. = FALSE)
  rel <- function(s) {
    if (!is.character(s) || length(s) != 1L || is.na(s)) stop("Give each table as one string", call. = FALSE)
    if (grepl("^\\s*(select|with|from)\\s", s, ignore.case = TRUE)) return(paste0("(", s, ")"))
    if (grepl("\\.(parquet|csv)$", s, ignore.case = TRUE) && !grepl("['()]", s)) return(paste0("'", s, "'"))
    s
  }
  need <- list(patients = c("id", "birth_date", "sex", "death_date"), rx = c("id", "date", "class"),
               dx = c("id", "date", "code"), encounters = c("id", "date"))
  src <- lapply(list(patients = patients, rx = rx, dx = dx, encounters = encounters), rel)
  col <- lapply(names(need), function(nm) {
    d <- DBI::dbGetQuery(con, paste("DESCRIBE SELECT * FROM", src[[nm]], "AS q"))
    ty <- stats::setNames(d$column_type, tolower(d$column_name))
    if (length(m <- setdiff(need[[nm]], names(ty)))) stop(nm, " lacks column(s): ", paste(m, collapse = ", "), call. = FALSE)
    ty
  })
  names(col) <- names(need)
  structure(list(con = con, src = src, col = col), class = "hitds3_db")
}

is_db <- function(x) inherits(x, "hitds3_db")

db_get <- function(db, ...) as.data.table(DBI::dbGetQuery(db$con, paste0(...)))

# SQL for an id or code as text
db_text <- function(db, tab, v) {
  ty <- db$col[[tab]][[v]]
  if (grepl("^(DOUBLE|FLOAT|DECIMAL.*)$", ty)) {       # what R writes for numeric columns
    q <- sprintf("q.\"%s\"", v)
    bad <- db_get(db, "SELECT ", q, " AS x FROM ", db$src[[tab]], " AS q WHERE ", q, " <> floor(", q, ") OR abs(", q, ") > 9007199254740992 LIMIT 1")
    if (nrow(bad)) stop(tab, ".", v, " is ", ty, " and holds ", bad$x, ": cast it to BIGINT or VARCHAR", call. = FALSE)
    return(sprintf("CAST(CAST(%s AS BIGINT) AS VARCHAR)", q))
  }
  if (!grepl("^(U?(TINY|SMALL|BIG|HUGE)INT|U?INTEGER|VARCHAR.*|ENUM.*)$", ty))
    stop(tab, ".", v, " is ", ty, ": cast it to BIGINT or VARCHAR", call. = FALSE)
  sprintf("CAST(q.\"%s\" AS VARCHAR)", v)
}

# SQL for a DATE; text is checked first, as strictly as in days()
db_date <- function(db, tab, v) {
  ty <- db$col[[tab]][[v]]; q <- sprintf("q.\"%s\"", v)
  if (grepl("^(DATE|TIMESTAMP(_S|_MS|_NS)?)$", ty)) return(sprintf("CAST(%s AS DATE)", q))
  if (ty == "\"NULL\"" || ty == "NULL") return("CAST(NULL AS DATE)")
  if (!grepl("^VARCHAR", ty) && !db_get(db, "SELECT count(", q, ") AS n FROM ", db$src[[tab]], " AS q")$n)
    return("CAST(NULL AS DATE)")                         # an all-NA column, which R writes as BOOLEAN
  if (!grepl("^VARCHAR", ty))
    stop(tab, ".", v, " is ", ty, ": cast it to DATE", if (grepl("TIME ZONE|TIMESTAMPTZ", ty)) " in the time zone you mean", call. = FALSE)
  x <- sprintf("TRY_CAST(CASE WHEN regexp_full_match(trim(%s), '[0-9]{4}-[0-9]{2}-[0-9]{2}([ T][0-9:.,+Zz -]*)?') THEN left(trim(%s), 10) END AS DATE)", q, q)
  bad <- db_get(db, "SELECT ", q, " AS x FROM ", db$src[[tab]], " AS q WHERE trim(", q, ") <> '' AND ", x, " IS NULL LIMIT 1")
  if (nrow(bad)) stop(tab, "$", v, " has values that are not valid YYYY-MM-DD dates, e.g. '", bad$x, "'", call. = FALSE)
  x
}

# An event table with id as text and day as an integer
db_events <- function(db, tab, also = character()) {
  dy <- sprintf("date_diff('day', DATE '1970-01-01', %s)", db_date(db, tab, "date"))
  sprintf("(SELECT %s AS id, %s AS day%s FROM %s AS q)", db_text(db, tab, "id"), dy,
          paste0(vapply(also, function(v) sprintf(", %s AS \"%s\"", db_text(db, tab, v), v), ""), collapse = ""), db$src[[tab]])
}

# Write a small table for joining; returns its name
db_put <- function(db, x) {
  nm <- basename(tempfile("hitds3_"))
  DBI::dbWriteTable(db$con, nm, as.data.frame(x), temporary = TRUE)
  nm
}
db_drop <- function(db, nm) DBI::dbExecute(db$con, paste("DROP TABLE IF EXISTS", nm))

# Distinct diagnosis codes with the form the R rules give them; dropped codes are left out
db_codes <- function(db, code_system) {
  voc <- "vocabulary" %in% names(db$col$dx)
  u <- db_get(db, "SELECT code, ", if (voc) "vocabulary, ", "count(*) AS n, count(*) FILTER (id IS NULL OR day IS NULL) AS bad FROM ",
              db_events(db, "dx", c("code", if (voc) "vocabulary")), " GROUP BY ALL")
  if (sum(u$bad)) warning("dx: dropped ", sum(u$bad), " row(s) with a missing id or date", call. = FALSE)
  if (code_system == "icd10cm" && voc) {
    ok <- u$vocabulary %in% "ICD10CM"
    if (any(!ok)) warning("dx: dropped ", sum(u$n[!ok]), " row(s) whose vocabulary is not ICD10CM", call. = FALSE)
    u <- u[ok]
  } else if (voc) {
    u <- u[, .(n = sum(n), bad = sum(bad)), by = code]
  }
  u$norm <- map_codes(u$code, code_system, voc)
  if (m <- sum(u$n[is.na(u$norm)])) warning("dx: dropped ", m, " row(s) with a blank or non-", code_system, " code", call. = FALSE)
  attr(u, "vocabulary") <- code_system == "icd10cm" && voc
  u[!is.na(u$norm)]
}

# The four tables, cut down to what build_cohort() needs
db_reduce <- function(db, study, other_classes, regex, code_system) {
  rx <- db_events(db, "rx", "class")
  k <- db_put(db, data.table(class = unique(c(study, other_classes))))
  s <- db_put(db, data.table(class = unique(study)))
  on.exit(for (z in c(k, s, ids, if (exists("cm", inherits = FALSE)) cm)) db_drop(db, z))
  ids <- basename(tempfile("hitds3_"))
  DBI::dbExecute(db$con, paste0("CREATE TEMP TABLE ", ids, " AS SELECT DISTINCT id FROM ", rx, " SEMI JOIN ", s, " USING (class) WHERE id IS NOT NULL"))
  date <- function(d) { d[, `:=`(date = as.Date(day, origin = "1970-01-01"), day = NULL)]; d[] }
  r <- date(db_get(db, "SELECT DISTINCT id, day, class FROM ", rx, " SEMI JOIN ", ids, " USING (id) SEMI JOIN ", k, " USING (class) WHERE day IS NOT NULL"))
  u <- db_codes(db, code_system)
  hit <- rep(FALSE, nrow(u)); for (re in regex) hit <- hit | grepl(re, u$norm)
  cm <- db_put(db, u[hit, .(code, norm)])
  d <- date(db_get(db, "SELECT DISTINCT id, day, norm AS code FROM ", db_events(db, "dx", c("code", if (attr(u, "vocabulary")) "vocabulary")),
    " JOIN ", cm, " USING (code) SEMI JOIN ", ids, " USING (id) WHERE day IS NOT NULL", if (attr(u, "vocabulary")) " AND vocabulary = 'ICD10CM'"))
  if ("end_date" %in% names(db$col$encounters)) {
    e <- db_get(db, "SELECT DISTINCT id, a AS date, b AS end_date FROM (SELECT ", db_text(db, "encounters", "id"), " AS id, ", db_date(db, "encounters", "date"), " AS a, ",
                db_date(db, "encounters", "end_date"), " AS b FROM ", db$src$encounters, " AS q) SEMI JOIN ", ids, " USING (id) WHERE a IS NOT NULL")
  } else {
    e <- db_get(db, "SELECT id, min(day) AS a, max(day) AS b FROM ", db_events(db, "encounters"), " SEMI JOIN ", ids, " USING (id) WHERE day IS NOT NULL GROUP BY id")
    e <- date(data.table(id = rep(e$id, 2L), day = c(e$a, e$b)))
  }
  p <- db_get(db, "SELECT * FROM (SELECT * REPLACE (", db_text(db, "patients", "id"), " AS id, ", db_date(db, "patients", "birth_date"), " AS birth_date, ",
              db_date(db, "patients", "death_date"), " AS death_date) FROM ", db$src$patients, " AS q) SEMI JOIN ", ids, " USING (id)")
  setnames(p, tolower(names(p)))
  list(patients = p, rx = r, dx = d, encounters = e)
}

# First post-index day and prevalence per outcome and patient, for build_outcomes()
db_outcomes <- function(db, cohort, code_system, exclude, always) {
  u <- db_codes(db, code_system)
  if (length(exclude)) u <- u[!grepl(exclude, u$norm) | u$norm %in% always]
  norm <- unique(u$norm)
  cm <- db_put(db, data.table(code = u$code, k = match(u$norm, norm)))
  co <- db_put(db, data.table(id = text(cohort$id), pid = seq_len(nrow(cohort)) - 1L, idx = as.integer(cohort$index), fu = as.double(cohort$fu)))
  on.exit(for (z in c(cm, co)) db_drop(db, z))
  z <- db_get(db, "SELECT k, pid, min(t) FILTER (t > 0 AND t <= fu) AS time, bool_or(t <= 0) AS prev FROM (SELECT k, pid, fu, day - idx AS t FROM ",
    db_events(db, "dx", c("code", if (attr(u, "vocabulary")) "vocabulary")), " JOIN ", cm, " USING (code) JOIN ", co, " USING (id) WHERE day IS NOT NULL",
    if (attr(u, "vocabulary")) " AND vocabulary = 'ICD10CM'", ") GROUP BY k, pid")
  z[, code := norm[k]]
  list(inc = z[!is.na(time), .(code, pid, time = as.double(time))], prev = z[prev == TRUE, .(code, pid)])
}

#' Read an OMOP CDM kept in DuckDB
#'
#' The DuckDB counterpart of [from_omop()], with the same rules.
#' @param con Open DuckDB connection.
#' @param drug_classes Named list: class label = drug concept ids.
#' @param schema Schema of the CDM tables, e.g. "main" or "cdm.main". NULL for the default.
#' @param descendants Expand `drug_classes` through CONCEPT_ANCESTOR.
#' @param follow_up "observation_period" (the period containing the index date), or "visits" for first visit start to last visit end.
#' @param code "concept" for condition_concept_id (use `code_system = "none"` afterwards) or
#'   "source" for the code and vocabulary of condition_source_concept_id.
#' @return `hitds3_db` object for [build_cohort()] and [build_outcomes()].
#' @export
omop_db <- function(con, drug_classes, schema = NULL, descendants = TRUE,
                    follow_up = c("observation_period", "visits"), code = c("concept", "source")) {
  follow_up <- match.arg(follow_up); code <- match.arg(code)
  if (!requireNamespace("DBI", quietly = TRUE) || !inherits(con, "duckdb_connection")) stop("con must be a DuckDB connection", call. = FALSE)
  check_classes(drug_classes)
  tb <- function(x) paste0(if (!is.null(schema)) paste0(schema, "."), x)
  has <- function(x) !inherits(try(DBI::dbGetQuery(con, paste("SELECT 1 FROM", tb(x), "LIMIT 0")), silent = TRUE), "try-error")
  db <- list(con = con)
  map <- rbindlist(lapply(names(drug_classes), function(k) data.table(class = k, cid = text(drug_classes[[k]]))))
  if (descendants) {
    if (!has("concept_ancestor")) stop("No CONCEPT_ANCESTOR table: set descendants = FALSE to use the given ids only", call. = FALSE)
    tmp <- db_put(db, map)
    map <- unique(rbind(map, db_get(db, "SELECT DISTINCT class, CAST(CAST(descendant_concept_id AS BIGINT) AS VARCHAR) AS cid FROM ", tb("concept_ancestor"),
                                    " JOIN ", tmp, " ON cid = CAST(CAST(ancestor_concept_id AS BIGINT) AS VARCHAR)")))
    db_drop(db, tmp)
  }
  if (anyDuplicated(map$cid)) warning(sum(duplicated(map$cid)), " drug concept(s) belong to more than one class", call. = FALSE)
  mp <- db_put(db, map)                                # used by the rx query, so it stays
  rx <- paste0("SELECT person_id AS id, drug_exposure_start_date AS date, class FROM ", tb("drug_exposure"), " JOIN ", mp, " ON cid = CAST(CAST(drug_concept_id AS BIGINT) AS VARCHAR)")
  if (length(m <- setdiff(names(drug_classes), db_get(db, "SELECT DISTINCT class FROM (", rx, ")")$class)))
    warning("No drug exposure matches class ", paste(m, collapse = ", "), call. = FALSE)
  if (!has("death")) warning("No DEATH table: nobody's follow-up ends at death", call. = FALSE)
  death <- if (has("death")) paste0("(SELECT min(CAST(d.death_date AS DATE)) FROM ", tb("death"), " d WHERE d.person_id = p.person_id)") else "CAST(NULL AS DATE)"
  patients <- paste0("SELECT p.person_id AS id, TRY_CAST(printf('%04d-%02d-%02d', CAST(p.year_of_birth AS INTEGER), CAST(coalesce(p.month_of_birth, 7) AS INTEGER), ",
    "CAST(coalesce(p.day_of_birth, 1) AS INTEGER)) AS DATE) AS birth_date, CASE p.gender_concept_id WHEN 8507 THEN 'M' WHEN 8532 THEN 'F' ELSE 'U' END AS sex, ",
    "CAST(CAST(p.race_concept_id AS BIGINT) AS VARCHAR) AS race, ", death, " AS death_date FROM ", tb("person"), " p")
  dx <- if (code == "concept")
    paste0("SELECT person_id AS id, condition_start_date AS date, CAST(CAST(condition_concept_id AS BIGINT) AS VARCHAR) AS code FROM ", tb("condition_occurrence"), " WHERE condition_concept_id <> 0")
  else paste0("SELECT person_id AS id, condition_start_date AS date, CAST(concept_code AS VARCHAR) AS code, vocabulary_id AS vocabulary FROM ", tb("condition_occurrence"),
              " LEFT JOIN ", tb("concept"), " ON condition_source_concept_id = concept_id")
  en <- if (follow_up == "visits")
    paste0("SELECT person_id AS id, visit_start_date AS date FROM ", tb("visit_occurrence"), " UNION ALL SELECT person_id, visit_end_date FROM ", tb("visit_occurrence"), " WHERE visit_end_date IS NOT NULL")
  else paste0("SELECT person_id AS id, observation_period_start_date AS date, observation_period_end_date AS end_date FROM ", tb("observation_period"))
  ehr_db(con, patients, rx, dx, en)
}

#' @export
print.hitds3_db <- function(x, ...) {
  cat("Tables in DuckDB for hitds3\n")
  for (nm in names(x$src)) cat(sprintf("  %-10s %s\n", nm, substr(gsub("\\s+", " ", x$src[[nm]]), 1L, 90L)))
  invisible(x)
}
