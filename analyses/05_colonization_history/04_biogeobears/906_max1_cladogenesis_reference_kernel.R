# Session-local dispatch to the package's reference COO kernel for singleton
# state spaces. The optimized kernel skips its final range-size category,
# omitting j transitions when only size1ranges exist. No package files change.
install_max1_reference_kernel <- function() {
 ns <- asNamespace("BioGeoBEARS")
 name <- "rcpp_calc_anclikes_sp_COOweights_faster"
 env <- ns
 while(!exists(name,envir=env,inherits=FALSE)) env <- parent.env(env)
 original <- get(name,envir=env,inherits=FALSE)
 if(isTRUE(attr(original,"max1_reference_dispatch"))) return(invisible(TRUE))
 reference <- get("rcpp_calc_anclikes_sp_COOprobs",envir=ns)
 fallback <- function(...) {
  a <- list(...)
  if(!is.null(a$l) && all(lengths(a$l)==1L)) {
   stopifnot(is.null(a$m),is.null(a$jts_matrix))
   # Both package routines return the same unnormalized event weights.
   # Convert per-ancestor COO lists into the optimized caller's column layout.
   z <- do.call(reference,a[intersect(names(a),names(formals(reference)))])
   return(list(as.integer(rep(seq_along(z[[3]])-1L,lengths(z[[3]]))),
    as.integer(unlist(z[[1]],use.names=FALSE)),as.integer(unlist(z[[2]],use.names=FALSE)),
    as.numeric(unlist(z[[3]],use.names=FALSE))))
  }
  do.call(original,a)
 }
 attr(fallback,"max1_reference_dispatch") <- TRUE
 locked <- bindingIsLocked(name,env)
 if(locked) unlockBinding(name,env)
 assign(name,fallback,envir=env)
 if(locked) lockBinding(name,env)
 invisible(TRUE)
}
install_max1_reference_kernel()
