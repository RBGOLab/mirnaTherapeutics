#' Put the `mirna-pipeline` command on your PATH
#'
#' The command-line tool ships inside the package. This links (or, where
#' symbolic links are unavailable, copies) it into a directory that is on your
#' `PATH`, so you can run `mirna-pipeline ...` from a terminal.
#'
#' @param dir Directory to install into. Default `~/.local/bin`; it is created
#'   if needed and must be on your `PATH` for the command to be found.
#' @param overwrite Replace an existing file of the same name.
#' @return The installed path, invisibly.
#' @examples
#' \donttest{
#' install_cli(dir = file.path(tempdir(), "bin"))
#' }
#' @export
install_cli <- function(dir = "~/.local/bin", overwrite = FALSE) {
  src <- system.file("bin", "mirna-pipeline", package = "mirnaTherapeutics")
  if (!nzchar(src)) stop("command-line script not found in the installed package", call. = FALSE)
  dir <- path.expand(dir)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dir, "mirna-pipeline")
  # file.exists() is FALSE for a dangling symlink, and Sys.readlink() is NA (not "")
  # for a path that does not exist, so test both carefully
  link <- Sys.readlink(dest)
  if (file.exists(dest) || (!is.na(link) && nzchar(link))) {
    if (!overwrite) stop(dest, " already exists; use overwrite = TRUE", call. = FALSE)
    unlink(dest)
  }
  linked <- suppressWarnings(file.symlink(src, dest))
  if (!isTRUE(linked)) {
    if (!file.copy(src, dest)) stop("could not install to ", dest, call. = FALSE)
    Sys.chmod(dest, "755")
  }
  on_path <- normalizePath(dir, mustWork = FALSE) %in%
    normalizePath(strsplit(Sys.getenv("PATH"), .Platform$path.sep)[[1]], mustWork = FALSE)
  message("Installed ", dest, if (!on_path) paste0("\n'", dir, "' is not on your PATH; add it to run `mirna-pipeline` directly."))
  invisible(dest)
}
