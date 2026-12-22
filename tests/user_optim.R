library(bbmle)

## 1. Runtime verification: mle2() defaults to method = "BFGS" via mle2.options,
##    unlike stats::optim() whose default method is "Nelder-Mead"
stopifnot(
    identical(mle2.options("optim.method"), "BFGS"),
    identical(mle2.options("optimizer"), "optim"),
    identical(eval(formals(stats::optim)$method)[1], "Nelder-Mead")
)

x <- 0:10
y <- c(26, 17, 13, 12, 20, 5, 9, 8, 5, 4, 8)
d <- data.frame(x, y)

fit_def <- mle2(y ~ dpois(lambda = ymax / (1 + x / xhalf)),
                start = list(ymax = 15, xhalf = 6), data = d)
stopifnot(
    identical(fit_def@method, "BFGS"),
    identical(fit_def@optimizer, "optim")
)

## 2. Runtime verification: optimizer = "user" with custom optimfun wrapper
nlminb_wrap <- function(par, fn, lower = -Inf, upper = Inf,
                        control = list(), ...) {
    res <- nlminb(start = par, objective = fn,
                  lower = lower, upper = upper, control = control)
    list(par = res$par, value = res$objective,
         convergence = res$convergence, message = res$message)
}

fit_user <- mle2(y ~ dpois(lambda = ymax / (1 + x / xhalf)),
                 start = list(ymax = 15, xhalf = 6), data = d,
                 lower = c(ymax = 1e-7, xhalf = 1e-7),
                 optimizer = "user", optimfun = nlminb_wrap)
stopifnot(
    identical(fit_user@optimizer, "user"),
    isTRUE(all.equal(coef(fit_user), coef(fit_def), tolerance = 1e-3))
)

## 3. Documentation regression checks (GH #37)
get_rd_obj <- function(topic) {
    if (nzchar(system.file("Meta", "Rd.rds", package = "bbmle"))) {
        return(tools::Rd_db("bbmle")[[paste0(topic, ".Rd")]])
    }
    rd_path <- if (file.exists(file.path("man", paste0(topic, ".Rd")))) {
        file.path("man", paste0(topic, ".Rd"))
    } else {
        file.path("..", "man", paste0(topic, ".Rd"))
    }
    tools::parse_Rd(rd_path)
}

rd_section_text <- function(rd, tag) {
    hits <- Filter(function(el) identical(attr(el, "Rd_tag"), tag), rd)
    paste(unlist(hits), collapse = "")
}

rd_arg_text <- function(rd, argname) {
    args <- Filter(function(el) identical(attr(el, "Rd_tag"), "\\arguments"), rd)
    items <- unlist(args, recursive = FALSE)
    items <- Filter(function(el) identical(attr(el, "Rd_tag"), "\\item"), items)
    for (it in items) {
        if (identical(paste(unlist(it[[1]]), collapse = ""), argname)) {
            return(paste(unlist(it[[2]]), collapse = ""))
        }
    }
    ""
}

rd_mle2 <- get_rd_obj("mle2")
rd_opts <- get_rd_obj("mle2.options")

method_doc <- rd_arg_text(rd_mle2, "method")
optimizer_doc <- rd_arg_text(rd_mle2, "optimizer")
examples_doc <- rd_section_text(rd_mle2, "\\examples")
opts_details <- rd_section_text(rd_opts, "\\details")

stopifnot(
    grepl("BFGS", method_doc, fixed = TRUE),
    grepl("Nelder-Mead", method_doc, fixed = TRUE),
    grepl("user", optimizer_doc, fixed = TRUE),
    grepl("optimfun", optimizer_doc, fixed = TRUE),
    grepl("optimizer = \"user\"", examples_doc, fixed = TRUE),
    grepl("BFGS", opts_details, fixed = TRUE),
    grepl("user", opts_details, fixed = TRUE)
)
