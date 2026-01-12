pkgname <- "cppTests"
source(file.path(R.home("share"), "R", "examples-header.R"))
options(warn = 1)
options(pager = "console")
library('cppTests')

base::assign(".oldSearch", base::search(), pos = 'CheckExEnv')
base::assign(".old_wd", base::getwd(), pos = 'CheckExEnv')
cleanEx()
nameEx("cppTests-package")
### * cppTests-package

flush(stderr()); flush(stdout())

### Name: cppTests-package
### Title: What the package does (short line)
### Aliases: cppTests-package cppTests
### Keywords: package

### ** Examples

~~ simple examples of the most important functions ~~



cleanEx()
nameEx("rcpparma_hello_world")
### * rcpparma_hello_world

flush(stderr()); flush(stdout())

### Name: RcppArmadillo-Functions
### Title: Set of functions in example RcppArmadillo package
### Aliases: rcpparma_hello_world rcpparma_innerproduct
###   rcpparma_outerproduct rcpparma_bothproducts

### ** Examples

  x <- sqrt(1:4)
  rcpparma_innerproduct(x)
  rcpparma_outerproduct(x)



### * <FOOTER>
###
cleanEx()
options(digits = 7L)
base::cat("Time elapsed: ", proc.time() - base::get("ptime", pos = 'CheckExEnv'),"\n")
grDevices::dev.off()
###
### Local variables: ***
### mode: outline-minor ***
### outline-regexp: "\\(> \\)?### [*]+" ***
### End: ***
quit('no')
