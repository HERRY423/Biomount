# Local Python SDK bridge. Requests use standard input so filenames, rules and
# text never become interpreter arguments. Values must be JSON-serializable.
.biomount_call <- function(operation, args, python) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite to use the Biomount R client.")
  if (!is.character(python) || length(python) != 1L || is.na(python) || !nzchar(python)) stop("Expected a Python executable.")
  if (is.null(names(args)) || anyNA(names(args)) || any(!nzchar(names(args))) || anyDuplicated(names(args))) {
    stop("Use unique named SDK options.")
  }
  # JSON null means "not supplied". Never silently drop a requested pin or age bound.
  invalid <- function(x) {
    if (is.list(x)) return(any(vapply(x, invalid, logical(1))))
    anyNA(x) || (is.numeric(x) && any(!is.finite(x)))
  }
  if (invalid(args)) stop("SDK options cannot contain missing or non-finite values.", call. = FALSE)
  code <- "from biomount.sdk import _r_call; _r_call()"
  request <- jsonlite::toJSON(list(operation, args), auto_unbox = TRUE, null = "null", digits = NA)
  result <- suppressWarnings(system2(python, c("-X", "utf8", "-c", shQuote(code)),
                                      input = enc2utf8(request), stdout = TRUE))
  if (!is.null(attr(result, "status"))) stop("Biomount call failed.", call. = FALSE)
  jsonlite::fromJSON(paste(result, collapse = "\n"), simplifyVector = FALSE)
}

biomount_watch <- function(path = NULL, ..., python = Sys.getenv("BIOMOUNT_PYTHON", "python")) {
  .biomount_call("watch", list(path = path, ...), python)
}

biomount_evaluate_claims <- function(rules, ..., python = Sys.getenv("BIOMOUNT_PYTHON", "python")) {
  .biomount_call("evaluate_claims", list(rules = rules, ...), python)
}

biomount_build_report <- function(rules, ..., python = Sys.getenv("BIOMOUNT_PYTHON", "python")) {
  .biomount_call("build_report", list(rules = rules, ...), python)
}

biomount_table_session <- function(name, table, key, row, tests, ..., python = Sys.getenv("BIOMOUNT_PYTHON", "python")) {
  .biomount_call("table_session", list(name = name, table = table, key = key, row = row, tests = tests, ...), python)
}

# A preview leaves the requested destination untouched. Pass its separately
# reviewed proposal_sha256 as expect_proposal to biomount_table_session.
biomount_propose_table <- function(name, table, key, row, tests, ..., python = Sys.getenv("BIOMOUNT_PYTHON", "python")) {
  biomount_table_session(name, table, key, row, tests, ..., preview = TRUE, python = python)
}
