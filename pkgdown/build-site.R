## Build the MastroLab pkgdown website.
##
## Run from the repository root:
##   Rscript pkgdown/build-site.R [destination]
##
## Builds into the target directory from a package checkout.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
    stop("Usage: Rscript pkgdown/build-site.R [destination]", call. = FALSE)
}

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
destArg <- if (length(args) == 1L) args[[1L]] else "docs"
destination <- if (grepl("^(/|[A-Za-z]:[/\\\\])", destArg)) {
    destArg
} else {
    file.path(root, destArg)
}
destination <- normalizePath(destination, winslash = "/", mustWork = FALSE)

## The destination is deleted before the build: refuse the repository root,
## any folder that contains it, and any existing package or git checkout.
withSlash <- function(p) if (endsWith(p, "/")) p else paste0(p, "/")
if (startsWith(withSlash(root), withSlash(destination))) {
    stop(
        "Refusing to build into '", destination, "': it is the repository ",
        "root or a folder that contains it, and it would be deleted. ",
        "Choose an empty or new folder such as 'docs'.",
        call. = FALSE
    )
}
if (dir.exists(destination) &&
    any(file.exists(file.path(destination, c("DESCRIPTION", ".git"))))) {
    stop(
        "Refusing to build into '", destination, "': it holds a ",
        "DESCRIPTION file or a .git folder, and it would be deleted. ",
        "Choose an empty or new folder such as 'docs'.",
        call. = FALSE
    )
}

if (dir.exists(destination)) {
    unlink(destination, recursive = TRUE, force = TRUE)
}
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
destination <- normalizePath(destination, mustWork = TRUE)

stage <- tempfile("MastroLab-site-")
dir.create(stage, recursive = TRUE)
on.exit(unlink(stage, recursive = TRUE, force = TRUE), add = TRUE)

inputs <- c(
    "DESCRIPTION", "NAMESPACE", "LICENSE", "LICENSE.md", "NEWS.md",
    "README.md", "AUTHORSHIP.md", "CONTRIBUTING.md", "_pkgdown.yml",
    "R", "man", "inst", "vignettes", "pkgdown"
)
missingInputs <- inputs[!file.exists(file.path(root, inputs))]
if (length(missingInputs) > 0L) {
    stop(
        "Missing required website inputs: ",
        paste(missingInputs, collapse = ", "),
        call. = FALSE
    )
}

copied <- vapply(inputs, function(item) {
    file.copy(
        file.path(root, item),
        stage,
        recursive = TRUE,
        copy.mode = FALSE
    )
}, logical(1L))
if (!all(copied)) {
    stop("Failed to stage all website inputs.", call. = FALSE)
}

## Copy .github pages (404.md and SUPPORT.md) without PR or issue templates.
for (ghDoc in c("404.md", "SUPPORT.md")) {
    ghSrc <- file.path(root, ".github", ghDoc)
    if (file.exists(ghSrc)) {
        dir.create(file.path(stage, ".github"), showWarnings = FALSE)
        file.copy(ghSrc, file.path(stage, ".github", ghDoc))
    }
}

## Generate example HTML reports inside the staged tree.
stageReports <- file.path(stage, "pkgdown", "assets", "reports")
unlink(stageReports, recursive = TRUE, force = TRUE)
assetScript <- file.path(stage, "pkgdown", "build-site-assets.R")
if (!file.exists(assetScript)) {
    stop("Missing pkgdown/build-site-assets.R.", call. = FALSE)
}
status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c(assetScript, "--reports-only", stageReports)
)
if (!identical(status, 0L)) {
    stop("Failed to generate example HTML reports for the site.", call. = FALSE)
}

## Validate pkgdown config and build site into destination.
pkgdown::check_pkgdown(stage)
pkgdown::build_site(
    stage,
    override = list(destination = destination),
    install = FALSE,
    preview = FALSE
)

## GitHub Pages marker.
file.create(file.path(destination, ".nojekyll"))

## Post-build verification gates.
internalFiles <- c(
    "PULL_REQUEST_TEMPLATE.html", "PULL_REQUEST_TEMPLATE.md",
    "ISSUE_TEMPLATE.html", "ISSUE_TEMPLATE.md"
)
leakedFiles <- internalFiles[file.exists(file.path(destination, internalFiles))]
if (length(leakedFiles) > 0L) {
    stop(
        "Internal maintainer files leaked into built site: ",
        paste(leakedFiles, collapse = ", "),
        call. = FALSE
    )
}

for (indexFile in c("sitemap.xml", "search.json")) {
    idxPath <- file.path(destination, indexFile)
    if (file.exists(idxPath)) {
        txt <- paste(readLines(idxPath, warn = FALSE), collapse = "\n")
        if (grepl("PULL_REQUEST_TEMPLATE\\.html|ISSUE_TEMPLATE", txt)) {
            stop(
                "Internal maintainer page indexed in ", indexFile, ".",
                call. = FALSE
            )
        }
    }
}

requiredAssets <- c(
    "index.html",
    "404.html",
    "logo.svg",
    "favicon.ico",
    "favicon.svg",
    "extra.css",
    "extra.js",
    "og-card.png",
    "meridian-mark.svg",
    "multiverse-data.js",
    "articles/plot-gallery.html",
    "figures/showcase-discovery-mastro.png",
    "figures/showcase-discovery-ring.png",
    "figures/showcase-forms-mastro.png",
    "figures/showcase-forms-ring.png",
    "figures/showcase-robustness-mastro.png",
    "figures/showcase-robustness-ring.png",
    "reports/qc-report.html",
    "reports/assessment-report.html",
    "reports/results-report.html"
)
missingAssets <- requiredAssets[
    !file.exists(file.path(destination, requiredAssets))
]
if (length(missingAssets) > 0L) {
    stop(
        "Built website is missing expected assets: ",
        paste(missingAssets, collapse = ", "),
        call. = FALSE
    )
}

if (nzchar(Sys.getenv("MASTROLAB_PUBLISH_SITE"))) {
    applePath <- file.path(destination, "articles", "case-study-mtbls59.html")
    apple <- xml2::read_html(applePath)
    hasTbl <- length(xml2::xml_find_all(
        apple,
        "//main//table[.//th[contains(., 'Calls matching a spiked standard')]]"
    )) >= 1L
    nImgs <- length(xml2::xml_find_all(
        apple,
        "//main//img[@alt and string-length(normalize-space(@alt)) > 0]"
    ))
    if (!hasTbl || nImgs < 2L) {
        stop(
            "Published MTBLS59 apple case study must include its recovery ",
            "table and at least two figures with alt text.",
            call. = FALSE
        )
    }
}

htmlPages <- c(
    file.path(destination, "index.html"),
    list.files(
        file.path(destination, "articles"),
        pattern = "\\.html$",
        full.names = TRUE
    )
)
htmlPages <- htmlPages[file.exists(htmlPages)]
missingAlt <- character()
imgXpath <- paste0(
    "//main//img[not(contains(concat(' ', normalize-space(@class), ' '), ",
    "' logo '))]"
)
for (pg in htmlPages) {
    doc <- xml2::read_html(pg)
    imgs <- xml2::xml_find_all(doc, imgXpath)
    for (im in imgs) {
        altVal <- trimws(xml2::xml_attr(im, "alt", default = ""))
        if (!nzchar(altVal)) {
            missingAlt <- c(
                missingAlt,
                paste0(
                    basename(dirname(pg)), "/", basename(pg),
                    " -> ", xml2::xml_attr(im, "src", default = "<unknown>")
                )
            )
        }
    }
}
if (length(missingAlt) > 0L) {
    stop(
        "Images missing non-empty alt text:\n  - ",
        paste(missingAlt, collapse = "\n  - "),
        call. = FALSE
    )
}

## Content gates over the built HTML and CSS.
## External-load and typed-value gates always stop the build.
readText <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
## The first capture group of every match of `pattern` in `text`.
allMatches <- function(pattern, text) {
    m <- gregexpr(pattern, text, perl = TRUE, ignore.case = TRUE)[[1L]]
    if (m[1L] < 0L) {
        return(character())
    }
    start <- attr(m, "capture.start")[, 1L]
    substring(text, start, start + attr(m, "capture.length")[, 1L] - 1L)
}
builtFiles <- list.files(
    destination, pattern = "\\.(html|css)$", recursive = TRUE,
    full.names = TRUE
)
relPath <- function(p) substring(p, nchar(destination) + 2L)
gateFailures <- character()

## External loads: no page loads anything from another host.
ymlLines <- readLines(file.path(root, "_pkgdown.yml"), warn = FALSE)
siteUrl <- sub("^url:\\s*", "", grep("^url:", ymlLines, value = TRUE)[1L])
siteUrl <- sub("/?$", "/", trimws(siteUrl))
loadPatterns <- c(
    tagSrc = "<(?:script|img|iframe)\\b[^>]*?\\bsrc\\s*=\\s*[\"']?\\s*(https?://[^\"'\\s>]+)",
    stylesheet = "<link\\b(?=[^>]*\\brel\\s*=\\s*[\"']?stylesheet)[^>]*?\\bhref\\s*=\\s*[\"']?\\s*(https?://[^\"'\\s>]+)",
    import = "@import\\s+(?:url\\()?\\s*[\"']?(https?://[^\"')\\s;]+)",
    cssUrl = "url\\(\\s*[\"']?(https?://[^\"')\\s]+)",
    scriptSrc = "\\.src\\s*=\\s*[\"'](https?://[^\"']+)"
)
externalLoads <- character()
for (f in builtFiles) {
    txt <- readText(f)
    urls <- unique(unlist(lapply(loadPatterns, allMatches, text = txt)))
    urls <- urls[!startsWith(urls, siteUrl)]
    if (length(urls) > 0L) {
        externalLoads <- c(externalLoads, paste0(relPath(f), " -> ", urls))
    }
}
if (length(externalLoads) > 0L) {
    hosts <- table(sub("^[^>]*-> https?://([^/:]+).*$", "\\1", externalLoads))
    cat(
        "Gate (external loads): FAIL (", length(externalLoads),
        " references; hosts: ",
        paste0(names(hosts), " (", hosts, ")", collapse = ", "), ")\n  - ",
        paste(unique(externalLoads), collapse = "\n  - "), "\n", sep = ""
    )
    gateFailures <- c(gateFailures, "external loads: a page loads from another host")
} else {
    cat("Gate (external loads): PASS (", length(builtFiles),
        " HTML and CSS files, no other host)\n", sep = "")
}

## Typed versions and counts equal the values computed from the sources.
treeVersion <- read.dcf(
    file.path(root, "DESCRIPTION"), fields = "Version"
)[1L, 1L]
mastroNamespace <- function() {
    if (requireNamespace("pkgload", quietly = TRUE)) {
        return(pkgload::load_all(root, quiet = TRUE, helpers = FALSE)$env)
    }
    installed <- as.character(utils::packageVersion("MastroLab"))
    if (!identical(installed, treeVersion)) {
        stop(
            "Installed MastroLab ", installed, " differs from the tree (",
            treeVersion, "); install pkgload to load the tree.",
            call. = FALSE
        )
    }
    asNamespace("MastroLab")
}
nsExports <- sub(
    "^export\\((.*)\\)$", "\\1",
    grep("^export\\(", readLines(file.path(root, "NAMESPACE")), value = TRUE)
)
computed <- c(
    plots = sum(startsWith(nsExports, "plot")) - ("plotData" %in% nsExports),
    methods = length(list.files(
        file.path(root, "inst", "methods"), pattern = "\\.md$",
        recursive = TRUE
    )),
    presets = length(setdiff(
        names(get(".journalPresetTable", envir = mastroNamespace())()),
        "default"
    )),
    articles = length(list.files(
        file.path(root, "vignettes"), pattern = "\\.Rmd$"
    )) + length(list.files(
        file.path(root, "vignettes", "articles"), pattern = "\\.Rmd$"
    ))
)
countPatterns <- c(
    plots = "\\b([0-9]+)(?:</strong><span>| |-)(?:MastroLab )?(?:plot functions|plot gallery|figures\\))",
    methods = "\\b([0-9]+)(?:</strong><span>| )(?:registered|methods\\))",
    presets = "\\b([0-9]+)(?:</strong><span>| )journal presets",
    articles = "\\b([0-9]+)(?:</strong><span>| )tutorials"
)
countFiles <- file.path(root, c(
    "pkgdown/index.md", "_pkgdown.yml", ".github/404.md",
    "vignettes/articles/plot-gallery.Rmd"
))
versionFiles <- file.path(root, c(
    "pkgdown/index.md", "pkgdown/assets/multiverse-data.json",
    "pkgdown/assets/multiverse-data.js", "pkgdown/extra.js", "CITATION.cff"
))
versionPattern <- paste0(
    "(?:MastroLab |(?<![-\\w])[Vv]ersion:? \"?)",
    "([0-9]+\\.[0-9]+\\.[0-9]+(?:\\.[0-9]+)?)"
)
typedProblems <- character()
nTyped <- 0L
for (f in versionFiles[file.exists(versionFiles)]) {
    found <- allMatches(versionPattern, readText(f))
    nTyped <- nTyped + length(found)
    bad <- unique(found[found != treeVersion])
    if (length(bad) > 0L) {
        typedProblems <- c(typedProblems, paste0(
            substring(f, nchar(root) + 2L), ": version ",
            paste(bad, collapse = ", "), " (DESCRIPTION: ", treeVersion, ")"
        ))
    }
}
for (f in countFiles[file.exists(countFiles)]) {
    txt <- readText(f)
    for (kind in names(countPatterns)) {
        found <- as.integer(allMatches(countPatterns[[kind]], txt))
        nTyped <- nTyped + length(found)
        bad <- unique(found[found != computed[[kind]]])
        if (length(bad) > 0L) {
            typedProblems <- c(typedProblems, paste0(
                substring(f, nchar(root) + 2L), ": ", kind, " ",
                paste(bad, collapse = ", "), " (computed: ",
                computed[[kind]], ")"
            ))
        }
    }
}
if (length(typedProblems) > 0L) {
    cat("Gate (typed values): FAIL\n  - ",
        paste(typedProblems, collapse = "\n  - "), "\n", sep = "")
    gateFailures <- c(gateFailures, "typed values differ from computed")
} else {
    cat(
        "Gate (typed values): PASS (", nTyped, " typed values; version ",
        treeVersion, "; ", paste0(names(computed), " = ", computed,
        collapse = ", "), ")\n", sep = ""
    )
}

if (length(gateFailures) > 0L) {
    stop(
        "Website gates failed: ", paste(gateFailures, collapse = "; "),
        call. = FALSE
    )
}

cat(
    "Website build and verification succeeded -> ", destination,
    " (", length(htmlPages), " HTML pages checked; 0 missing alt; 0 leaks).\n",
    sep = ""
)
