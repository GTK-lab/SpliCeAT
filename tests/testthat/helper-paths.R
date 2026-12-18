# Shared by all test files: locate the repository and its module scripts.
repo_root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
module_scripts <- function(module) {
  file.path(repo_root, "workflow", "modules", module, "workflow", "scripts")
}
