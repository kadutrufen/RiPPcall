test_that("full local benchmark parity passes when enabled", {
    skip_if_not(
        identical(Sys.getenv("RIPPCALL_RUN_FULL_PARITY"), "true"),
        "Set RIPPCALL_RUN_FULL_PARITY=true to run full Polar/Sentinel parity."
    )
    parity_script <- system.file(
        "scripts", "verify_frozen_v11_parity.R",
        package = "RiPPcall"
    )
    skip_if_not(nzchar(parity_script) && file.exists(parity_script))
    exit_code <- system2("Rscript", shQuote(parity_script))
    expect_equal(exit_code, 0L)
})
