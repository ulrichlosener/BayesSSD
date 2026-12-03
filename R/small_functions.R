########################## SMALL FUNCTIONS ###########################

# Model fitting
fit_lmer <- function(x) {
    suppressMessages({
    fitted_model <- lme4::lmer(resp ~ intervention + control - 1 + (1 | id), data = x)})
    return(fitted_model)
}

# Obtain the variance covariance matrix
varcov <- function(output.lmer, number) {
    varcov <- matrix(stats::vcov(output.lmer)[number], nrow = 1, ncol = 1)
    return(varcov)
}

# Obtain variances
get_variances <- function(output.lmer, row) {
    variances <- as.data.frame(lme4::VarCorr(output.lmer))
    value <- variances[row, 4]
    return(value)
}

# Marking singular matrices
marker_func <- function(output.lmer) {
    ifelse(lme4::isSingular(output.lmer), marker <- 1, marker <- 0)
}

# Extract results
extract_res <- function(x, number) {
    results <- x[[number]]
    return(results)
}

# Rounding half away from zero
round2 <- function(number, decimals = 0) {
    sign_number <- sign(number)
    number <- abs(number) * 10^decimals
    number <- number + 0.5 + sqrt(.Machine$double.eps)
    number <- trunc(number)
    number <- number / 10 ^ decimals
    number * sign_number
}
# Source: https://stackoverflow.com/questions/66600344/commercial-rounding-in-r-i-e-always-round-up-from-5/66600470#66600470
