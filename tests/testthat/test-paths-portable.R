# Output records and staging must recognise absolute paths on every platform. Before this test,
# only paths starting with "/" counted as absolute, so on Windows (GitHub CI, 2026-12-01, run
# 46754326741) "C:/..." was joined to the working directory and every staged output was reported
# "outside" its own folder. Expected values follow from the path syntax, not from dndsR's output.

test_that("absolute paths are recognised on every platform", {
  expect_identical(
    .is_abs_path(c("/a/b", "C:/a", "c:\\a", "\\\\server\\share", "a/b", "./a", "C:a", "", "a:b/c")),
    c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("record paths that are absolute or climb out of their folder are not safe", {
  expect_identical(
    .safe_rel(c("a/b.tsv", "C:/a.tsv", "d:\\a.tsv", "/a.tsv", "..\\a.tsv", "a\\..\\b", "../a", "a/..")),
    c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("a resolved path uses / and an output in a folder is inside it, however it is spelled", {
  d <- withr::local_tempdir()
  sub <- file.path(d, "c")
  dir.create(sub)
  back <- function(x) gsub("/", "\\\\", x)   # the spelling Windows' tempdir() uses
  expect_false(grepl("\\\\", .resolved_path(sub)))
  expect_identical(.rel_in(file.path(sub, "x_qc.tsv"), sub), "x_qc.tsv")
  expect_identical(.rel_in(file.path(sub, "new", "x.tsv"), sub), "new/x.tsv")
  withr::with_dir(d, expect_identical(.rel_in("./c/x_qc.tsv", sub), "x_qc.tsv"))
  expect_true(is.na(.rel_in(file.path(d, "x.tsv"), sub)))
  if (.Platform$OS.type == "windows") {
    expect_identical(.rel_in(back(file.path(sub, "x.tsv")), back(sub)), "x.tsv")
  }
})

test_that("a stored absolute input path is read as given, not joined to the record's folder", {
  expect_identical(.input_path("C:/data/g.fa", "/out"), "C:/data/g.fa")
  expect_identical(.input_path("/data/g.fa", "/out"), "/data/g.fa")
  expect_identical(.input_path("g.fa", "/out"), file.path("/out", "g.fa"))
})
