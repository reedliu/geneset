test_that("KEGG REST preserves membership IDs, names, and the upstream date", {
  local_mocked_bindings(kegg_rest_text = function(path) switch(path,
    "link/hsa/module" = "md:hsa_M00001\thsa:3098\nmd:hsa_M99999\thsa:3099\n",
    "list/module" = "M00001\tGlycolysis: first step\n",
    "info/kegg" = "module\t583  2026/11/09\n",
    stop("Unexpected KEGG request ", path)
  ))
  expect_message(
    result <- getKEGG("human", "module", source = "rest", data_dir = withr::local_tempdir()),
    "^geneset KEGG module for hsa [(]2026-11-09[)] [|] Version sha256-[0-9a-f]{12}\n$"
  )
  expect_equal(result$geneset, data.frame(id = c("M00001", "M99999"), gene = c("3098", "3099")))
  expect_equal(result$geneset_name$name, c("Glycolysis: first step", "M99999"))
  expect_identical(attr(result, "annotation")$official_date, "2026-11-09")
  expect_error(getKEGG(source = "rest", version = "2026-07-27-000000000000"), "current release")
})

test_that("KEGG REST reuses downloads until they expire or the user refreshes", {
  directory <- withr::local_tempdir()
  cache <- file.path(directory, "upstream", "kegg_rest", "hsa", "pathway.rds")
  requests <- 0L
  online <- TRUE
  local_mocked_bindings(fetch_kegg_rest = function(org, category) {
    requests <<- requests + 1L
    if (!online) stop("Network unavailable.")
    structure(list(geneset = data.frame(id = "hsa00010", gene = "10327")),
              annotation = list(official_date = "2026-12-04"))
  })
  fetch <- function(...) suppressMessages(getKEGG(source = "rest", data_dir = directory, ...))

  first <- attr(fetch(), "annotation")
  cached <- attr(fetch(), "annotation")
  expect_false(first$cached)
  expect_true(cached$cached)
  expect_match(first$content_id, "^sha256-[0-9a-f]{12}$")
  expect_identical(cached$content_id, first$content_id)
  expect_equal(requests, 1L)
  expect_false(attr(fetch(refresh = TRUE), "annotation")$cached)
  expect_false(attr(fetch(version = "latest"), "annotation")$cached)
  expect_equal(requests, 3L)

  Sys.setFileTime(cache, Sys.time() - 25 * 3600)
  online <- FALSE
  expect_warning(cached <- fetch(), "Using the cached data")
  expect_true(attr(cached, "annotation")$cached)
  expect_error(fetch(refresh = TRUE), "Network unavailable")
})

test_that("local KEGG snapshots check the requested version and file checksums", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "pathway"))
  files <- paste0("pathway/hsa_", c("geneset", "geneset_name"), ".fst")
  paths <- file.path(dir, files)
  fst::write_fst(data.frame(id = "hsa00010", gene = "10327"), paths[1])
  fst::write_fst(data.frame(id = "hsa00010", name = "Glycolysis"), paths[2])
  index <- list(schema_version = 1L, source = "kegg", date = "2026-12-08",
                version = "0123456789ab",
                files = as.list(setNames(vapply(paths, annotation_sha256, ""), files)))
  jsonlite::write_json(index, file.path(dir, "manifest.json"), auto_unbox = TRUE)
  result <- suppressMessages(getKEGG(annotation_dir = dir, version = annotation_release_id(index)))
  expect_equal(result$geneset$gene, "10327")
  expect_error(getKEGG(annotation_dir = dir, version = "2026-07-27-000000000000"),
               "This KEGG snapshot contains version")
  fst::write_fst(data.frame(id = "hsa00010", gene = "2"), paths[1])
  expect_error(getKEGG(annotation_dir = dir), "Verified annotation file is unavailable")
})

test_that("historical KEGG memberships use an immutable name archive", {
  withr::local_options(geneset.annotation_url = NULL, geneset.annotation_message = TRUE,
                       geneset.annotation_versions = c(go = "2026-12-01-020e672d9b2c"))
  index <- list(source = "kegg", date = "2026-12-08", version = "5874a23ed098",
                official_date = "2026-12-04")
  name_version <- "2026-12-08-c4a5396c72f3"
  local_mocked_bindings(
    read_published_gene_sets = function(source, paths, data_dir, method, pin, base_url,
                                        accepts = function(index) TRUE, ...) {
      expect_identical(base_url, kegg_oss_base())
      if (length(paths) == 2L) return(NULL)
      expect_true(accepts(index))
      paired <- c(index, list(files = list("pathway/hsa_geneset_name.fst" = "checksum")))
      expect_false(accepts(paired))
      expect_true(is.null(pin) || identical(pin, annotation_release_id(index)))
      expect_identical(unname(paths), "pathway/hsa_geneset.fst")
      structure(list(geneset = data.frame(id = c("hsa00010", "hsa99999"), gene = c("1", "2"))),
                annotation = index)
    },
    versioned_gene_sets = function(source, paths, data_dir, method, version) {
      expect_named(paths, "geneset_name")
      expect_identical(version, name_version)
      list(geneset_name = data.frame(id = c("hsa00010", "hsa00020"),
                                     name = c("Glycolysis", "Unused")))
    }
  )
  expect_message(sets <- getKEGG(),
                 "^geneset KEGG pathway for hsa [(]2026-12-04[)] [|] Version 2026-12-08-5874a23ed098\n$")
  expect_identical(sets$geneset_name$name, c("Glycolysis", "hsa99999"))
  expect_identical(attr(sets, "annotation")$version, "5874a23ed098")
  expect_identical(attr(sets, "annotation")$name_version, name_version)
  pinned <- suppressMessages(getKEGG(version = annotation_release_id(index)))
  expect_identical(pinned, sets)
})

test_that("KEGG prefers same-release pathway names and reports missing KO files", {
  withr::local_options(geneset.annotation_url = NULL, geneset.annotation_message = FALSE,
                       geneset.annotation_versions = NULL)
  index <- list(date = "2026-12-08", version = "5874a23ed098",
                files = list("pathway/hsa_geneset.fst" = "checksum"))
  local_mocked_bindings(
    fetch_annotation_index = function(...) index,
    read_published_gene_sets = function(source, paths, data_dir, method, pin, base_url, ...) {
      if (dirname(paths[["geneset"]]) == "ko") return(NULL)
      expect_identical(pin, "2026-12-10-123456789abc")
      expect_identical(paths[["geneset_name"]], "pathway/hsa_geneset_name.fst")
      list(geneset = data.frame(id = "hsa00010", gene = "1"),
           geneset_name = data.frame(id = "hsa00010", name = "Same release"))
    },
    versioned_gene_sets = function(...) stop("Unexpected fallback")
  )
  expect_identical(getKEGG(version = "2026-12-10-123456789abc")$geneset_name$name,
                   "Same release")
  expect_error(getKEGG(category = "ko", version = annotation_release_id(index)),
               "does not include ko for hsa")
})

test_that("KEGG snapshot failures report the resource without the download URL", {
  paths <- c(geneset = "pathway/hsa_geneset.fst")
  index <- list(source = "kegg", date = "2026-12-08", version = "5874a23ed098",
                files = as.list(setNames(strrep("0", 64L), paths)))
  local_mocked_bindings(geneset_download = function(url, ...) {
    message("Download failed: ", url)
    FALSE
  })
  expect_no_message(
    expect_error(
      read_annotation_release(index, paths, "https://snapshot.example.org",
                              withr::local_tempdir(), method = NULL),
      "^Annotation download failed verification: pathway/hsa_geneset[.]fst$"
    )
  )
})

test_that("KEGG KO and BRITE use the names from their versioned snapshot", {
  withr::local_options(geneset.annotation_url = NULL, geneset.annotation_message = FALSE)
  release <- "2026-12-08-0123456789ab"
  local_mocked_bindings(
    read_published_gene_sets = function(source, paths, data_dir, method, pin, base_url, ...) {
      expect_identical(pin, release)
      expect_identical(base_url, kegg_oss_base())
      category <- dirname(paths[["geneset"]])
      expect_identical(paths[["geneset"]], paste0(category, "/ssyn_geneset.fst"))
      expect_identical(paths[["geneset_name"]], paste0(category, "/terms_geneset_name.fst"))
      list(geneset = data.frame(id = "present", gene = "1"),
           geneset_name = data.frame(id = c("absent", "present"), name = c("Other", "Match")))
    }
  )
  for (category in c("ko", "brite")) {
    sets <- getKEGG("ssyn", category, version = release)
    expect_identical(sets$geneset_name, data.frame(id = "present", name = "Match"))
  }
})

test_that("KEGG versions follow the organism and category in each manifest", {
  withr::local_options(geneset.annotation_url = NULL, geneset.annotation_versions = NULL)
  current <- list(date = "2026-12-09", version = "e1a6a810df70",
                  files = list("ko/hsa_geneset.fst" = "sha", "ko/terms_geneset_name.fst" = "sha"))
  archive <- list(date = "2026-12-08", version = "c4a5396c72f3",
                  files = list("enzyme/hsa_geneset.fst" = "sha", "enzyme/hsa_geneset_name.fst" = "sha"))
  local_mocked_bindings(
    fetch_annotation_index = function(url, source) {
      if (startsWith(url, kegg_oss_base())) current else archive
    },
    read_published_gene_sets = function(...) NULL
  )
  expect_identical(annotationVersions("kegg")$id,
                   c(annotation_release_id(current), annotation_release_id(archive)))
  expect_identical(annotationVersions("kegg", category = "ko")$id,
                   annotation_release_id(current))
  enzymes <- annotationVersions("kegg", org = "hsa", category = "enzyme")
  expect_identical(enzymes$id, annotation_release_id(archive))
  expect_true(enzymes$latest)
  expect_error(annotationVersions("kegg", org = "mmu", category = "enzyme"),
               "No published or cached KEGG enzyme release for mmu")
  expect_error(getKEGG("hsa", "enzyme", version = annotation_release_id(current)),
               'Try version = "2026-12-08-c4a5396c72f3"')
})
