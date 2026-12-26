# Two models of the same repeated yes/no outcome, with real dropout, and a comparison at month 12.
# Trial of two tablets for toenail infection (De Backer et al., 1998): 294 patients, up to 7 visits.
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

g <- geeglm(y ~ time * new, id = id, data = d, family = binomial, corstr = "exchangeable")
m <- glmer(y ~ time * new + (1 | id), data = d, family = binomial, nAGQ = 25,
           control = glmerControl(optimizer = "bobyqa"))
stopifnot(g$geese$error == 0, !isSingular(m), is.null(m@optinfo$conv$lme4$messages))
sd_id <- sqrt(VarCorr(m)$id[1, 1])
est <- function(b, se, model) data.frame(model, term = names(b), estimate = b, se, odds_ratio = exp(b),
                                         low = exp(b - 1.96 * se), high = exp(b + 1.96 * se))
beta <- rbind(est(coef(g), sqrt(diag(vcov(g))), "GEE, population average"),
              est(fixef(m), sqrt(diag(as.matrix(vcov(m)))), "GLMM, one patient"))
beta$ratio_to_gee <- beta$estimate / rep(coef(g), 2)
write.csv(beta, file.path(out, "repeated_models.csv"), row.names = FALSE)

grid <- expand.grid(time = c(0, 1, 2, 3, 6, 9, 12), new = 0:1)
x <- model.matrix(~ time * new, grid)
at_mean <- function(b) drop(x %*% b)
pred <- cbind(grid, gee = plogis(at_mean(coef(g))), glmm_typical_patient = plogis(at_mean(fixef(m))),
              glmm_averaged = marginal_prob(at_mean(fixef(m)), sd_id))
write.csv(pred, file.path(out, "repeated_predictions.csv"), row.names = FALSE)

# Who stops coming? A visit is "last" when the patient has no later record.
last <- ave(d$visit, d$id, FUN = max)
at_risk <- d[d$visit < 7, ]
at_risk$stops <- as.integer(at_risk$visit == last[d$visit < 7])
drop <- glm(stops ~ y + new + factor(visit), binomial, at_risk)
w <- summary(drop)$coefficients["y", ]
visits <- data.frame(visit = 1:7, patients = as.integer(table(factor(d$visit, 1:7))),
                     moderate_or_severe = as.numeric(tapply(d$y, factor(d$visit, 1:7), mean)))
write.csv(visits, file.path(out, "repeated_attendance.csv"), row.names = FALSE)
info <- data.frame(patients = 294, visits = nrow(d), attended_visit_7 = sum(d$visit == 7), random_intercept_sd = sd_id,
                   dropout_odds_ratio_if_infected = exp(w[1]), low = exp(w[1] - 1.96 * w[2]), high = exp(w[1] + 1.96 * w[2]))
write.csv(info, file.path(out, "repeated_dropout.csv"), row.names = FALSE)

# Month 12 among patients whose infection was moderate or severe at the first visit. The baseline visit precedes
# treatment, so this subgroup keeps the randomized comparison. It was chosen after the data were seen.
start <- d[d$visit == 1 & d$y == 1, "id"]
bad <- d[d$id %in% start, ]
newcombe <- function(x1, n1, x2, n2) {   # 95% interval for p1 - p2 (Newcombe 1998, method 10)
  w <- function(x, n) prop.test(x, n, correct = FALSE)$conf.int
  p1 <- x1 / n1; p2 <- x2 / n2
  a <- suppressWarnings(w(x1, n1)); b <- suppressWarnings(w(x2, n2))
  p1 - p2 + c(-1, 1) * sqrt(c((p1 - a[1])^2 + (b[2] - p2)^2, (a[2] - p1)^2 + (p2 - b[1])^2))
}
compare <- function(rows, analysis) {
  n <- tapply(rows$y, factor(rows$new, 0:1), length); x <- tapply(rows$y, factor(rows$new, 0:1), sum)
  ci <- newcombe(x[["1"]], n[["1"]], x[["0"]], n[["0"]])
  data.frame(analysis, terbinafine = x[["1"]], terbinafine_n = n[["1"]], itraconazole = x[["0"]], itraconazole_n = n[["0"]],
             difference = x[["1"]] / n[["1"]] - x[["0"]] / n[["0"]], low = ci[1], high = ci[2],
             fisher_p = fisher.test(rbind(c(x[["1"]], n[["1"]] - x[["1"]]), c(x[["0"]], n[["0"]] - x[["0"]])))$p.value)
}
month12 <- rbind(compare(bad[bad$visit == 7, ], "observed at the last scheduled visit"),
                 compare(bad[bad$visit == last[d$id %in% start], ], "last observation carried forward"))
write.csv(month12, file.path(out, "month12.csv"), row.names = FALSE)
by_arm <- aggregate(y ~ visit + new, d, function(v) c(patients = length(v), share = mean(v)))
by_arm <- cbind(by_arm[c("visit", "new")], by_arm$y)
started <- aggregate(y ~ visit + new, bad, mean)
by_arm$share_if_moderate_or_severe_at_start <- started$y[match(paste(by_arm$visit, by_arm$new), paste(started$visit, started$new))]
write.csv(by_arm, file.path(out, "repeated_by_arm.csv"), row.names = FALSE)
info$never_moderate_or_severe <- sum(tapply(d$y, d$id, max) == 0)
info$moderate_or_severe_at_start <- length(start)
info$gee_interaction_p <- summary(g)$coefficients["time:new", "Pr(>|W|)"]
info$glmm_interaction_p <- summary(m)$coefficients["time:new", "Pr(>|z|)"]
write.csv(info, file.path(out, "repeated_dropout.csv"), row.names = FALSE)
print(month12, digits = 3); print(beta, digits = 3); print(pred, digits = 3); print(visits, digits = 3); print(info, digits = 3)
