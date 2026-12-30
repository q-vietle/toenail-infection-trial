# Repeated yes/no outcome in a trial of two tablets for toenail infection (De Backer et al., 1998).
# The outcome is the separation of the nail plate from the nail bed (onycholysis), moderate or severe against none or mild.
# 294 patients in the public file, up to 7 visits.
library(geepack)
library(lme4)
source("R/marginal_prob.R")
out <- "outputs/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::data("toenail", package = "HSAUR3")
d <- toenail
d$y <- as.integer(d$outcome != "none or mild")
d$id <- as.integer(as.character(d$patientID))
d <- d[order(d$id, d$visit), ]
d$new <- as.integer(d$treatment == "terbinafine")
stopifnot(!anyDuplicated(d[c("id", "visit")]), length(unique(d$id)) == 294)
d$early <- pmin(d$time, 6)       # months up to month 6
d$late <- pmax(d$time - 6, 0)    # months after month 6

# 1. Every patient at the last scheduled visit, then the patients with moderate or severe separation at the first visit.
# The first visit precedes treatment. The subgroup was chosen after the data were seen.
last <- ave(d$visit, d$id, FUN = max)
start <- d$id[d$visit == 1 & d$y == 1]
newcombe <- function(x1, n1, x2, n2) {   # 95% interval for p1 - p2 (Newcombe 1998, method 10)
  w <- function(x, n) suppressWarnings(prop.test(x, n, correct = FALSE)$conf.int)
  p1 <- x1 / n1; p2 <- x2 / n2; a <- w(x1, n1); b <- w(x2, n2)
  p1 - p2 + c(-1, 1) * sqrt(c((p1 - a[1])^2 + (b[2] - p2)^2, (a[2] - p1)^2 + (p2 - b[1])^2))
}
compare <- function(rows, patients, analysis) {
  arm <- factor(rows$new, 0:1); n <- tapply(rows$y, arm, length); x <- tapply(rows$y, arm, sum)
  ci <- newcombe(x[["1"]], n[["1"]], x[["0"]], n[["0"]])
  data.frame(patients, analysis, terbinafine = x[["1"]], terbinafine_n = n[["1"]], itraconazole = x[["0"]], itraconazole_n = n[["0"]],
             difference = x[["1"]] / n[["1"]] - x[["0"]] / n[["0"]], low = ci[1], high = ci[2],
             fisher_p = fisher.test(rbind(c(x[["1"]], n[["1"]] - x[["1"]]), c(x[["0"]], n[["0"]] - x[["0"]])))$p.value)
}
seen <- d$visit == 7; final <- d$visit == last; sub <- d$id %in% start
last_visit <- rbind(compare(d[seen, ], "all", "observed"), compare(d[final, ], "all", "last observation carried forward"),
                    compare(d[seen & sub, ], "separation at the start", "observed"),
                    compare(d[final & sub, ], "separation at the start", "last observation carried forward"))
write.csv(last_visit, file.path(out, "last_visit.csv"), row.names = FALSE)

by_arm <- aggregate(y ~ visit + new, d, function(v) c(patients = length(v), share = mean(v)))
by_arm <- cbind(by_arm[c("visit", "new")], by_arm$y)
started <- aggregate(y ~ visit + new, d[sub, ], mean)
by_arm$share_if_moderate_or_severe_at_start <- started$y[match(paste(by_arm$visit, by_arm$new), paste(started$visit, started$new))]
write.csv(by_arm, file.path(out, "repeated_by_arm.csv"), row.names = FALSE)

# 2. Two models with one slope per treatment (straight line), and the same models with a slope that changes at month 6.
fit_gee <- function(f) {
  g <- geeglm(f, id = id, data = d, family = binomial, corstr = "exchangeable"); stopifnot(g$geese$error == 0); g
}
fit_glmm <- function(f) {
  m <- glmer(f, data = d, family = binomial, nAGQ = 25,
             control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5, rhoend = 1e-9)))
  stopifnot(!isSingular(m), is.null(m@optinfo$conv$lme4$messages)); m
}
g <- fit_gee(y ~ time * new);                     g0 <- fit_gee(y ~ time + new)
gk <- fit_gee(y ~ (early + late) * new);          gk0 <- fit_gee(y ~ early + late + new)
m <- fit_glmm(y ~ time * new + (1 | id));         m0 <- fit_glmm(y ~ time + new + (1 | id))
mk <- fit_glmm(y ~ (early + late) * new + (1 | id)); mk0 <- fit_glmm(y ~ early + late + new + (1 | id))
sd_id <- sqrt(VarCorr(m)$id[1, 1])

est <- function(b, se, model, trend) data.frame(model, trend, term = names(b), estimate = b, se, odds_ratio = exp(b),
                                                low = exp(b - 1.96 * se), high = exp(b + 1.96 * se))
gee_rows <- function(f, trend) est(coef(f), sqrt(diag(vcov(f))), "GEE", trend)
glmm_rows <- function(f, trend) est(fixef(f), sqrt(diag(as.matrix(vcov(f)))), "Random intercept", trend)
write.csv(rbind(gee_rows(g, "straight line"), glmm_rows(m, "straight line"), gee_rows(gk, "slope changes at month 6"),
                glmm_rows(mk, "slope changes at month 6")), file.path(out, "repeated_models.csv"), row.names = FALSE)

# Does the trend differ between treatments? Wald test for GEE, likelihood ratio test for the random-intercept model.
wald <- function(a, b) { x <- anova(a, b); c(x$Df, x$X2, x[["P(>|Chi|)"]]) }
lrt <- function(a, b) { x <- anova(a, b); c(x$Df[2], x$Chisq[2], x[["Pr(>Chisq)"]][2]) }
tests <- as.data.frame(rbind(wald(g, g0), lrt(m, m0), wald(gk, gk0), lrt(mk, mk0)))
names(tests) <- c("df", "chi_square", "p")
tests <- cbind(model = rep(c("GEE", "Random intercept"), 2), trend = rep(c("straight line", "slope changes at month 6"), each = 2),
               tests, aic = c(NA, AIC(m), NA, AIC(mk)))
write.csv(tests, file.path(out, "trend_tests.csv"), row.names = FALSE)

grid <- expand.grid(time = c(0, 1, 2, 3, 6, 9, 12), new = 0:1)
grid$early <- pmin(grid$time, 6); grid$late <- pmax(grid$time - 6, 0)
line <- model.matrix(~ time * new, grid); kink <- model.matrix(~ (early + late) * new, grid)
write.csv(cbind(grid[c("time", "new")], gee = plogis(drop(line %*% coef(g))), glmm_averaged = marginal_prob(drop(line %*% fixef(m)), sd_id),
                gee_slope_change = plogis(drop(kink %*% coef(gk)))), file.path(out, "repeated_predictions.csv"), row.names = FALSE)

# 3. Who is in the file, and who stops coming? A visit is "last" when the patient has no later record.
at_risk <- d[d$visit < 7, ]
at_risk$stops <- as.integer(at_risk$visit == last[d$visit < 7])
w <- summary(glm(stops ~ y + new + factor(visit), binomial, at_risk))$coefficients["y", ]
info <- data.frame(patients = 294, visits = nrow(d), seen_at_last_visit = sum(seen), last_visit_month_min = min(d$time[seen]),
                   last_visit_month_median = median(d$time[seen]), last_visit_month_max = max(d$time[seen]),
                   never_moderate_or_severe = sum(tapply(d$y, d$id, max) == 0), moderate_or_severe_at_start = length(start),
                   random_intercept_sd = sd_id, dropout_odds_ratio = exp(w[1]), dropout_low = exp(w[1] - 1.96 * w[2]),
                   dropout_high = exp(w[1] + 1.96 * w[2]))
write.csv(info, file.path(out, "patients.csv"), row.names = FALSE)
print(last_visit, digits = 3); print(tests, digits = 3); print(info, digits = 3)
