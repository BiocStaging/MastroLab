## Separation of colors for color-blind readers: Machado, Oliveira
## and Fernandes (2009) severity-1.0 simulation of protanopia and
## deuteranopia (doi:10.1109/TVCG.2009.113) in linear RGB, then Euclidean
## OKLab distance (Ottosson 2020) times 100, the smaller of the two.

cvdMachado <- list(
    protan = matrix(c(
        0.152286, 1.052583, -0.204868,
        0.114503, 0.786281, 0.099216,
        -0.003882, -0.048116, 1.051998
    ), 3, byrow = TRUE),
    deutan = matrix(c(
        0.367322, 0.860646, -0.227968,
        0.280085, 0.672501, 0.047413,
        -0.011820, 0.042940, 0.968881
    ), 3, byrow = TRUE)
)

cvdOklab <- function(hex, kind) {
    srgb <- grDevices::col2rgb(hex) / 255
    lin <- ifelse(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055)^2.4)
    lin <- pmin(pmax(cvdMachado[[kind]] %*% lin, 0), 1)
    toLms <- matrix(c(
        0.4122214708, 0.5363325363, 0.0514459929,
        0.2119034982, 0.6806995451, 0.1073969566,
        0.0883024619, 0.2817188376, 0.6299787005
    ), 3, byrow = TRUE)
    toLab <- matrix(c(
        0.2104542553, 0.7936177850, -0.0040720468,
        1.9779984951, -2.4285922050, 0.4505937099,
        0.0259040371, 0.7827717662, -0.8086757660
    ), 3, byrow = TRUE)
    toLab %*% (toLms %*% lin)^(1 / 3)
}

## Smallest red-green distance between any two of the first k colors.
cvdWorstPair <- function(hex, k) {
    hex <- hex[seq_len(k)]
    dist <- function(kind) {
        as.matrix(stats::dist(t(cvdOklab(hex, kind)))) * 100
    }
    rg <- pmin(dist("protan"), dist("deutan"))
    min(rg[upper.tri(rg)])
}
