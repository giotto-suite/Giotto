norm_methods <- c("default", "library", "log", "osmfish", "pearson",
    "quantile", "tf-idf", "l2", "arcsinh", "clr", "gamma_pearson")

test_that("every normParam method is declared and passes validateParam()", {
    d <- GiottoGenerics::paramDeclarations("normParam")
    d <- d[d$package == "Giotto", , drop = FALSE]
    expect_setequal(d$method, norm_methods)
    expect_true(all(d$entry == "Giotto::normParam"))
    for (cl in d$class) {
        expect_identical(GiottoGenerics::validateParam(cl), character(),
            label = cl)
    }
})

test_that("normParam() makes each declared class with its defaults", {
    p <- normParam("log", base = 10)
    expect_s4_class(p, "logNormParam")
    expect_identical(p$base, 10)
    expect_identical(p$offset, 1)
    expect_s4_class(normParam("LOG"), "logNormParam")
    expect_s4_class(normParam("Giotto::log"), "logNormParam")
    # tf-idf leaves sub_method and the log settings to processData()
    expect_null(normParam("tf-idf")$sub_method)
})

test_that("paramCall() records the call that remakes the param", {
    p <- normParam("log", base = 10)
    cl <- GiottoGenerics::paramCall(p)
    expect_identical(cl, quote(Giotto::normParam("log", base = 10, offset = 1)))
    expect_identical(eval(cl)@param, p@param)
})
