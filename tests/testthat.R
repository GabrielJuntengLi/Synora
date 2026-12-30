# This file is the entry point `R CMD check` uses to run the testthat suite.
# Without it the tests under tests/testthat/ are silently skipped.
library(testthat)
library(Synora)

test_check("Synora")
