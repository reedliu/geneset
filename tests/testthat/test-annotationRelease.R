test_that("GO uses a verified release and falls back as a complete set", {
  cache <- withr::local_tempdir()
  remote <- withr::local_tempdir()
  withr::local_options(geneset.annotation_url = NULL)

  paths <- c("mf/human_mf_geneset.fst", "mf/human_mf_geneset_name.fst")
  dir.create(file.path(remote, "mf"))
  table <- data.frame(id = "GO:0003674", gene = "TP53")
  names <- data.frame(id = "GO:0003674", name = "molecular function")
  fst::write.fst(table, file.path(remote, paths[[1L]]))
  fst::write.fst(names, file.path(remote, paths[[2L]]))
  index <- list(schema_version = 1L, source = "go", date = "2026-12-01",
                version = "0123456789ab",
                upstream = list(version = "1.0", url = "https://example.invalid/internal"),
                files = as.list(stats::setNames(
                  vapply(file.path(remote, paths), annotation_sha256, character(1)), paths)))
  current <- index
  index_url <- NULL
  local_mocked_bindings(
    fetch_annotation_index = function(url, source) {
      index_url <<- url
      current
    },
    geneset_download = function(url, destfile, data_dir, ...) {
      relative <- sub("^.*/releases/[^/]+/", "", url)
      file.copy(file.path(remote, relative), destfile)
    }
  )

  expect_message(found <- getGO("human", "mf", data_dir = cache), "2026-12-01-0123456789ab")
  expect_identical(index_url, paste0(
    "https://genekitr-china.oss-accelerate.aliyuncs.com/",
    "anno/geneset/v1/staging/reedliu/go/latest.json"
  ))
  expect_identical(found$geneset, table)
  expect_identical(found$geneset_name, names)
  expect_identical(found$type, "mf")
  expect_identical(attr(found, "annotation")$date, "2026-12-01")
  expect_identical(attr(found, "annotation")$upstream, list(version = "1.0"))
  current$releases <- list(list(date = "2026-11-01", version = "000000000001"))
  expect_identical(annotationVersions("go")$id,
                   c("2026-12-01-0123456789ab", "2026-11-01-000000000001"))

  current$date <- "2027-01-01"
  current$version <- "a123456789ab"
  new_table <- data.frame(id = "GO:0003674", gene = "BRCA")
  fst::write.fst(new_table, file.path(remote, paths[[1L]]))
  current$files[[1L]] <- annotation_sha256(file.path(remote, paths[[1L]]))
  current$files[[2L]] <- paste(rep("0", 64L), collapse = "")
  expect_message(fallback <- getGO("human", "mf", data_dir = cache), "2026-12-01-0123456789ab")
  expect_identical(fallback$geneset, table)
  expect_identical(fallback$geneset_name, names)

  current <- NULL
  expect_identical(annotationVersions("go", data_dir = cache, offline = TRUE)$id,
                   "2026-12-01-0123456789ab")
  expect_true(attr(annotationVersions("go", data_dir = cache), "cached"))
  withr::local_options(geneset.annotation_versions = c(go = "2026-12-01-0123456789ab"))
  expect_message(pinned <- getGO("human", "mf", data_dir = cache), "2026-12-01-0123456789ab")
  expect_identical(pinned$geneset, table)
  expect_identical(
    suppressMessages(getGO("human", "mf", data_dir = cache,
                           version = "2026-12-01-0123456789ab"))$geneset,
    table
  )
  withr::local_options(geneset.annotation_versions = c(go = "2027-01-01-a123456789ab"))
  expect_error(getGO("human", "mf", data_dir = cache), "Pinned go annotation")
  expect_identical(
    suppressMessages(getGO("human", "mf", data_dir = cache, version = "latest"))$geneset,
    table
  )
})

test_that("versioned datasets do not fall back to unversioned files", {
  cache <- withr::local_tempdir()
  withr::local_options(geneset.annotation_versions = NULL)
  local_mocked_bindings(
    fetch_annotation_index = function(...) NULL,
    geneset_download = function(...) stop("Unexpected unversioned download")
  )
  expect_error(getWiki("human", data_dir = cache),
               "No published or verified cached annotation")
  expect_error(getGO("e_coli", data_dir = cache, version = "latest"),
               "No published or verified cached annotation")
})

test_that("PROGENy pins preserve weights and offline caches by organism", {
  cache <- withr::local_tempdir()
  file <- tempfile(fileext = ".fst")
  withr::defer(unlink(file))
  withr::local_options(geneset.annotation_message = FALSE,
                       geneset.annotation_versions = c(go = "2026-12-01-0123456789ab"))
  network <- data.frame(source = c("MAPK", "MAPK"), target = c("DUSP6", "FOS"),
                        weight = c(-1.5, 0.75), p_value = c(0.001, 0.02))
  fst::write.fst(network, file)
  index <- list(schema_version = 1L, source = "progeny", date = "2026-12-01",
                version = "0123456789ab", official_date = "2020-01-17",
                files = list(mouse_network.fst = annotation_sha256(file)))
  local_mocked_bindings(fetch_annotation_index = function(...) index,
                        geneset_download = function(url, destfile, ...) file.copy(file, destfile))

  result <- getRegulatorySet("progeny", "mouse", top = 1, data_dir = cache)
  expect_identical(result$network, network[1, ])
  expect_identical(attr(result, "annotation")$id_type, "SYMBOL")
  versions <- annotationVersions("progeny", "mouse", data_dir = cache, offline = TRUE)
  expect_identical(versions$official_date, "2020-01-17")
  pinned <- getRegulatorySet("progeny", "mouse", version = versions$id, data_dir = cache,
                             offline = TRUE)
  expect_identical(pinned$network, network)
  expect_error(annotationVersions("progeny", "human", data_dir = cache, offline = TRUE),
               "No published or cached version")
  expect_identical(unname(annotationCatalog(source = "progeny", data_dir = cache,
                                            offline = TRUE)$organism), "Mus musculus")
})

test_that("direct database getters use the same releases and metadata", {
  read_snapshot <- function(source, paths, data_dir, method, version, offline = FALSE) {
    structure(list(geneset = data.frame(id = "term", gene = "gene")),
              annotation = list(source = source, date = "2026-12-01", version = version))
  }
  local_mocked_bindings(versioned_gene_sets = read_snapshot)
  withr::local_options(geneset.annotation_message = FALSE)
  reference <- list(interpro = getInterPro, bgee = getBgee, hpa = getHPA,
                    rhea = getRhea, string = getSTRING)
  for (source in names(reference)) {
    expect_identical(reference[[source]](version = "latest"),
                     getReferenceSet(source, version = "latest"))
  }

  disease <- list(do = getDO, disgenet = getDisGeNET, ncg_v7 = getNCG,
                  covid19 = getCOVID19, hpo = getHPO, orphadata = getOrphadata)
  for (source in names(disease)) {
    expect_identical(disease[[source]](version = "latest"),
                     getHgDisease(source, version = "latest"))
  }
  expect_identical(getNCG("v6"), getHgDisease("ncg_v6"))
  expect_identical(getBrainMarkers, getPanglaoDB)
})
