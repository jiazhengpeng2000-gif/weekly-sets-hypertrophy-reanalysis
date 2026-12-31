# The native encoding is used by read.csv and by the upstream R object.
for (loc in c("C.UTF-8","C.utf8","en_US.UTF-8","UTF-8",".UTF-8")) {
 if (isTRUE(l10n_info()[["UTF-8"]])) break
 suppressWarnings(Sys.setlocale("LC_CTYPE",loc))
}
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Install a UTF-8 locale before running this analysis.")
