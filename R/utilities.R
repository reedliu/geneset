map_go_org <- function(org) {
  key <- species_name_key(org)
  species <- geneset::go_org
  index <- match(key, species_words(species$latin_full_name))
  if (is.na(index)) index <- match(key, species_words(species$common_name))
  if (is.na(index)) {
    choices <- c(species$common_name, stats::setNames(species$latin_full_name, species$common_name))
    species_error(org, "getGO", choices)
  }
  species$common_name[[index]]
}

map_kegg_org <- function(org, data_dir = NULL, check_catalog = TRUE) {
  key <- species_name_key(org)
  code <- tolower(trimws(org))
  species <- geneset::kegg_org
  if (code %in% species$kegg_name) return(code)
  index <- match(key, species_words(species$latin_full_name))
  if (is.na(index)) index <- match(key, species_words(species$common_name))
  if (!is.na(index)) return(species$kegg_name[[index]])

  if (grepl("^[a-z][a-z0-9]{2,5}$", code)) {
    choices <- stats::setNames(species$common_name, species$kegg_name)
    if (check_catalog && is.null(getOption("geneset.annotation_url")) &&
        length(species_suggestions(org, choices))) {
      catalog <- tryCatch(read_species_catalog(data_dir), error = function(e) NULL)
      organisms <- catalog$databases$kegg$organisms
      if (length(organisms) && !code %in% names(organisms)) {
        species_error(org, "getKEGG", choices)
      }
    }
    return(code)
  }

  codes <- published_kegg_codes(key, data_dir)
  if (length(codes) == 1L) return(codes)
  if (length(codes) > 1L) {
    stop("Several KEGG organisms match '", org, "'. Choose a code from geneset::findSets().",
         call. = FALSE)
  }
  species_error(org, "getKEGG", kegg_species_choices(data_dir))
}

pathway_organism <- function(source, organism) {
  requested <- tolower(gsub(" ", "_", trimws(organism), fixed = TRUE))
  for (base_url in annotation_base_urls(source)) {
    index <- fetch_annotation_index(paste0(base_url, "/latest.json"), source)
    names <- grep("^[A-Za-z_]+_geneset[.]fst$", names(index$files), value = TRUE)
    candidates <- sub("_geneset[.]fst$", "", names)
    hit <- match(requested, tolower(candidates))
    if (!is.na(hit)) return(candidates[[hit]])
  }
  NA_character_
}

map_pathway_org <- function(org, source, species, getter) {
  key <- species_name_key(org)
  index <- match(key, species_words(species$latin_full_name))
  if (is.na(index)) index <- match(key, species_words(species$common_name))
  if (!is.na(index)) return(gsub(" ", "_", species$latin_full_name[[index]], fixed = TRUE))
  available <- pathway_organism(source, key)
  if (!is.na(available)) return(available)
  species_error(org, getter, c(species$common_name, species$latin_full_name))
}

map_wiki_org <- function(org) {
  map_pathway_org(org, "wikipathway", geneset::wiki_org, "getWiki")
}

map_msigdb_org <- function(org) {
  key <- species_name_key(custom_go_label(org, "org"))
  species <- geneset::msigdb_org
  latin <- trimws(as.character(species$latin_full_name))
  common <- trimws(as.character(species$common_name))
  index <- match(key, species_words(latin))
  if (is.na(index)) index <- match(key, species_words(common))
  if (is.na(index)) species_error(org, "getMsigdb", c(common, latin))
  gsub(" ", "_", latin[[index]], fixed = TRUE)
}

map_reactome_org <- function(org) {
  map_pathway_org(org, "reactome", geneset::reactome_org, "getReactome")
}

map_mesh_org <- function(org) {
  key <- species_name_key(org)
  species <- geneset::mesh_org
  index <- match(tolower(trimws(org)), species$mesh_org)
  if (is.na(index)) index <- match(key, species_words(species$latin_full_name))
  if (!is.na(index)) return(species$mesh_org[[index]])
  species_error(org, "getMesh", c(species$mesh_org, species$latin_full_name))
}

map_enrichrdb_org <- function(org) {
  key <- species_name_key(org)
  sites <- names(enrichr_sites)
  index <- match(key, species_name_key(sites))
  if (is.na(index)) key else sites[[index]]
}

#--- get web server file size ---#
check_web_size <- function(url) {
  if (length(url) != 1L || is.na(url) || !nzchar(url)) {
    return(NA_real_)
  }

  header <- tryCatch(
    RCurl::getURL(
      url,
      nobody = TRUE,
      header = TRUE,
      followlocation = TRUE,
      failonerror = TRUE,
      connecttimeout = 5L,
      timeout = 20L
    ),
    error = function(e) NA_character_
  )

  if (length(header) != 1L || is.na(header) || !nzchar(header)) {
    return(NA_real_)
  }

  lines <- unlist(strsplit(header, "\\r?\\n"))
  hits <- grep("^Content-Length\\s*:", lines, ignore.case = TRUE, value = TRUE)

  if (length(hits) == 0L) {
    return(NA_real_)
  }

  value <- sub("^[^:]+:\\s*", "", utils::tail(hits, 1L))
  size <- suppressWarnings(as.numeric(trimws(value)))

  if (length(size) != 1L || is.na(size) || !is.finite(size) || size < 0) {
    return(NA_real_)
  }

  size
}

#--- create data dir ---#
make_dir <- function(data_dir) {
  if (length(data_dir) != 1L || is.na(data_dir) || !nzchar(data_dir)) {
    stop("`data_dir` must be one non-empty directory path.", call. = FALSE)
  }

  if (!dir.exists(data_dir)) {
    ok <- dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(ok) && !dir.exists(data_dir)) {
      stop(
        "Cannot create/access directory: ", data_dir,
        "\nPlease specify a writable `data_dir`.",
        call. = FALSE
      )
    }
  }

  invisible(data_dir)
}


#--- download function ---#
# url: web url
# destfile: local file name
# data_dir: destfile directory
# method: "auto" (default), "wininet" (for windows)
# web_f_size: file size on webserver; NA means unavailable
# local_f_size: local file size
#
# Download is first written to a temporary file and only replaces the cache
# after a successful, non-empty download. Thus a failed update does not destroy
# a previously valid local file.
geneset_download <- function(url, destfile, data_dir,
                             method = NULL,
                             web_f_size = NA_real_,
                             local_f_size = 0) {

  if (is.null(method)) {
    method <- getOption("geneset.download.method")
  }
  if (is.null(method) || !nzchar(method)) {
    method <- "auto"
  }

  local_exists <- file.exists(destfile)
  local_f_size <- suppressWarnings(as.numeric(local_f_size)[1L])
  web_f_size <- suppressWarnings(as.numeric(web_f_size)[1L])

  if (is.na(local_f_size) || !is.finite(local_f_size)) {
    local_f_size <- 0
  }
  if (is.na(web_f_size) || !is.finite(web_f_size)) {
    web_f_size <- NA_real_
  }

  need_download <- !local_exists ||
    (!is.na(web_f_size) && !identical(as.numeric(local_f_size), as.numeric(web_f_size)))

  if (!need_download) {
    return(invisible(TRUE))
  }

  if (local_exists) {
    message("Detected new version data, updating...")
  }

  make_dir(dirname(destfile))
  tmpfile <- tempfile(
    pattern = paste0(basename(destfile), "."),
    tmpdir = dirname(destfile),
    fileext = ".part"
  )
  on.exit(unlink(tmpfile), add = TRUE)

  status <- tryCatch(
    utils::download.file(
      url = url,
      destfile = tmpfile,
      quiet = TRUE,
      method = method,
      mode = "wb"
    ),
    error = function(e) {
      message(
        "Auto download failed: ", conditionMessage(e), "\n",
        "Please download manually via: ", url, "\n",
        "Then save to: ", data_dir
      )
      return(1L)
    },
    warning = function(w) {
      # Convert download warnings into a clean failure so that an existing
      # cache is never overwritten by a partial/HTML error response.
      message(
        "Auto download warning: ", conditionMessage(w), "\n",
        "URL: ", url
      )
      return(1L)
    }
  )

  tmp_size <- if (file.exists(tmpfile)) as.numeric(file.info(tmpfile)$size) else 0
  ok <- identical(as.integer(status), 0L) && is.finite(tmp_size) && tmp_size > 0

  if (ok && !is.na(web_f_size) && tmp_size != web_f_size) {
    message(
      "Downloaded file size does not match server Content-Length; ",
      "keeping the existing cache if available."
    )
    ok <- FALSE
  }

  if (!ok) {
    if (!local_exists) {
      message(
        "No valid local cache is available.\n",
        "Please download manually via: ", url, "\n",
        "Then save to: ", destfile
      )
    }
    return(invisible(FALSE))
  }

  copied <- file.copy(tmpfile, destfile, overwrite = TRUE)
  if (!isTRUE(copied)) {
    message("Downloaded successfully but failed to update local cache: ", destfile)
    return(invisible(FALSE))
  }

  invisible(TRUE)
}

#--- web url ---#
web.url <- function(){
  x = "https://genekitr-china.oss-accelerate.aliyuncs.com"
  return(x)
}
