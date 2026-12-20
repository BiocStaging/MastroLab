## PNG and TIFF exports where R's default bitmap device needs X11: on a
## unix-alike whose `bitmapType` option is "Xlib" (a build without X11, or a
## user's or site's setting), `png()` and `tiff()` are opened with
## `type = "cairo"` when cairo is available; every other session opens the
## device without a `type` argument.

test_that("the bitmap type is cairo only for Xlib on unix with cairo", {
    grid <- expand.grid(
        bt = c("Xlib", "cairo", "cairo-png", "quartz", "<NULL>"),
        os = c("unix", "windows"), cairo = c(TRUE, FALSE),
        stringsAsFactors = FALSE
    )
    for (i in seq_len(nrow(grid))) {
        g <- grid[i, ]
        bt <- if (identical(g$bt, "<NULL>")) NULL else g$bt
        got <- MastroLab:::.bitmapTypeArgs(bt, g$os, g$cairo)
        want <- if (identical(bt, "Xlib") && g$os == "unix" && g$cairo) {
            list(type = "cairo")
        } else {
            list()
        }
        expect_identical(
            got, want, info = paste(g$bt, g$os, g$cairo)
        )
    }
})

test_that("PNG and TIFF are written with bitmapType Xlib and no display", {
    skipIfFastTests()
    skip_if_not(
        MastroLab:::.hasWorkingCairo(),
        "working cairo graphics not available"
    )
    skip_if_not(identical(.Platform$OS.type, "unix"), "unix-alikes only")
    withr::local_options(bitmapType = "Xlib")
    ## No X11 display can be opened, whatever the machine has.
    withr::local_envvar(DISPLAY = NA)
    p <- ggplot2::ggplot(
        data.frame(a = 1:3, b = c(2, 1, 3)), ggplot2::aes(a, b)
    ) + ggplot2::geom_point()
    tmpDir <- withr::local_tempdir()
    for (ext in c("png", "tiff")) {
        f <- file.path(tmpDir, paste0("xlib.", ext))
        out <- saveFigure(p, f, spec = "nature", verbose = FALSE)
        expect_true(file.exists(out), info = ext)
        expect_gt(file.info(out)$size, 200)
    }
})
