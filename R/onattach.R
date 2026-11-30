.onAttach <- function(libname, pkgname) {
  ## This has been moved here so the environment is only set once.
  vsni.init()
  packageStartupMessage(pkgname, " attached from ", libname)
}
vsni.init <- function(askuser = FALSE, msgout = message) {
  if (requireNamespace("ASRtools", quietly = TRUE)) {
    if (packageVersion("ASRtools") < "0.1.1") {
      warning(
        "Incompatible version of ASRtools detected (must be at least 0.0.1).",
        "\n  Please, run `remotes::install_github('VSNinternational/asrtools', dependencies = TRUE)`",
        call. = FALSE
      )
    }
  } else {
    warning(
      "Package 'ASRtools' is not available.",
      "\n  Please, run `remotes::install_github('VSNinternational/asrtools', dependencies = TRUE)`",
      call. = FALSE
    )
  }
  if (requireNamespace("ASRgwas", quietly = TRUE)) {
    if (packageVersion("ASRgwas") < "1.1.1") {
      warning(
        "Incompatible version of ASRgwas detected (must be at least 1.1.0).",
        "\n  Please, run `remotes::install_github('VSNinternational/asrgwas', dependencies = TRUE)`",
        call. = FALSE
      )
    }
  } else {
    warning(
      "Package 'ASRgwas' is not available.",
      "\n  Please, run `remotes::install_github('VSNinternational/asrgwas', dependencies = TRUE)`",
      call. = FALSE
    )
  }
  if (requireNamespace("asreml", quietly = TRUE)) {
    if (packageVersion("asreml") < "4.1.0.176") {
      warning(
        "Incompatible version of asreml detected (must be at least 4.1.0.176).",
        "\n  Please, download latest version at: https://asreml.kb.vsni.co.uk/asreml-r-4-download/",
        call. = FALSE
      )
    }
  } else {
    warning(
      "Package 'asreml' is not available.",
      "\n  Please, download latest version at: https://asreml.kb.vsni.co.uk/asreml-r-4-download/",
      call. = FALSE
    )
  }
  TRUE
}
