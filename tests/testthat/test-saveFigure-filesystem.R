## Tests of saveFigure() filesystem semantics:
## 1. Overwriting a symlink writes through the link without replacing it.
## 2. Overwriting a file retains its file mode.
## 3. A failed TIFF draw removes its temporary staging file.
## 4. Writable file in a read-only directory succeeds; read-only new path names
##    permissions.

test_that("saveFigure writes through a symlink without replacing the link", {
    skip_on_os("windows")
    p <- plotFeature(exampleData(), features = "M0001")
    tmpDir <- tempfile("savefig_sym_")
    dir.create(tmpDir, recursive = TRUE)
    on.exit(unlink(tmpDir, recursive = TRUE), add = TRUE)

    realFile <- file.path(tmpDir, "target.pdf")
    linkFile <- file.path(tmpDir, "link.pdf")
    writeLines("placeholder", realFile)
    okLink <- file.symlink(realFile, linkFile)
    skip_if_not(isTRUE(okLink), "Symlinks unavailable")
    beforeMd5 <- unname(tools::md5sum(realFile))

    saveFigure(p, linkFile, overwrite = TRUE, verbose = FALSE)
    expect_true(nzchar(Sys.readlink(linkFile)))
    expect_identical(Sys.readlink(linkFile), realFile)
    expect_false(identical(unname(tools::md5sum(realFile)), beforeMd5))
    expect_gt(file.info(realFile)$size, 100)
})

test_that("saveFigure preserves existing file mode on overwrite", {
    skip_on_os("windows")
    p <- plotFeature(exampleData(), features = "M0001")
    tmpDir <- tempfile("savefig_mode_")
    dir.create(tmpDir, recursive = TRUE)
    on.exit(unlink(tmpDir, recursive = TRUE), add = TRUE)

    target <- file.path(tmpDir, "fig.pdf")
    writeLines("placeholder", target)
    Sys.chmod(target, mode = "0640", use_umask = FALSE)
    skip_if_not(
        identical(as.character(file.info(target)$mode), "640"),
        "File system does not honor POSIX file modes"
    )
    expect_identical(as.character(file.info(target)$mode), "640")

    saveFigure(p, target, overwrite = TRUE, verbose = FALSE)
    expect_identical(as.character(file.info(target)$mode), "640")
})

test_that("saveFigure removes temporary TIFF file after a failed draw", {
    tmpDir <- tempfile("savefig_tiff_")
    dir.create(tmpDir, recursive = TRUE)
    on.exit(unlink(tmpDir, recursive = TRUE), add = TRUE)

    badPlot <- ggplot2::ggplot(
        data.frame(x = 1:3), ggplot2::aes(x = .data$x, y = .data$noSuchCol)
    ) + ggplot2::geom_point()

    before <- list.files(tempdir(), full.names = TRUE)
    target <- file.path(tmpDir, "fail.tiff")
    expect_error(saveFigure(badPlot, target, verbose = FALSE))
    after <- list.files(tempdir(), full.names = TRUE)
    leaked <- setdiff(after, before)
    expect_length(leaked, 0L)
    expect_false(file.exists(target))
})

test_that("saveFigure handles read-only dirs and names permissions on error", {
    skipIfFastTests()
    skip_on_os("windows")
    skip_if(identical(Sys.info()[["effective_user"]], "root"))
    p <- plotFeature(exampleData(), features = "M0001")
    roDir <- tempfile("savefig_ro_")
    dir.create(roDir, recursive = TRUE)
    on.exit({
        Sys.chmod(roDir, mode = "0755", use_umask = FALSE)
        unlink(roDir, recursive = TRUE)
    }, add = TRUE)

    writableTarget <- file.path(roDir, "existing.pdf")
    writeLines("old", writableTarget)
    Sys.chmod(writableTarget, mode = "0644", use_umask = FALSE)
    Sys.chmod(roDir, mode = "0555", use_umask = FALSE)
    skip_if_not(
        identical(as.character(file.info(roDir)$mode), "555"),
        "File system does not honor POSIX directory modes"
    )

    ## A writable file in a read-only directory can be overwritten.
    beforeMd5 <- unname(tools::md5sum(writableTarget))
    saveFigure(p, writableTarget, overwrite = TRUE, verbose = FALSE)
    expect_false(identical(unname(tools::md5sum(writableTarget)), beforeMd5))

    ## New file in a read-only directory fails with permission explanation.
    newTarget <- file.path(roDir, "new.pdf")
    expect_error(
        saveFigure(p, newTarget, overwrite = TRUE, verbose = FALSE),
        regexp = "permission|not writable",
        ignore.case = TRUE,
        class = "mastro_error_backend"
    )
})
