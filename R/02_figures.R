# Draws the figures of README.md and writes their numbers to outputs/readme_numbers.csv.
# Reads the tables written by R/01_analysis.R.
library(ggplot2)
read <- function(name) read.csv(file.path("outputs", "tables", paste0(name, ".csv")))
blue <- "#257de0"; orange <- "#f47230"; pale <- "#b9cfe8"; grey <- "#9a9a9a"; ink <- "#1a1a1a"
theme_set(theme_minimal(base_size = 12) + theme(
  panel.grid = element_blank(), plot.title = element_text(face = "bold", colour = ink, size = 14),
  plot.title.position = "plot", axis.line.x = element_line(colour = "#c4c4c4"), axis.title = element_text(colour = "#666666"),
  axis.text = element_text(colour = "#666666"), legend.position = "top", legend.justification = "left",
  legend.title = element_blank(), strip.text = element_text(hjust = 0, colour = ink), plot.margin = margin(8, 14, 6, 8)))
save <- function(plot, name, height) {
  ggsave(file.path("outputs", "figures", paste0(name, ".png")), plot, width = 8, height = height, dpi = 180, bg = "white")
}
arms <- c("0" = "Itraconazole", "1" = "Terbinafine")
arm_colours <- c(Itraconazole = orange, Terbinafine = blue)
months <- c(0, 1, 2, 3, 6, 9, 12)   # planned month of visits 1 to 7

# Every patient at every visit
utils::data("toenail", package = "HSAUR3")
d <- data.frame(id = as.integer(as.character(toenail$patientID)), visit = toenail$visit,
                bad = toenail$outcome != "none or mild", arm = ifelse(toenail$treatment == "terbinafine", arms[["1"]], arms[["0"]]))
wide <- tapply(d$bad, list(d$id, factor(d$visit, 1:7)), any)
rank <- do.call(order, c(lapply(1:7, function(v) -ifelse(is.na(wide[, v]), 0, wide[, v])), list(as.integer(rownames(wide)))))
d$row <- match(d$id, as.integer(rownames(wide))[rank])
d$row <- ave(d$row, d$arm, d$visit * 0, FUN = function(r) match(r, sort(unique(r))))
save(ggplot(d, aes(factor(visit), row, fill = ifelse(bad, "Moderate or severe", "None or mild"))) + geom_tile(width = 0.94, height = 1) +
       facet_wrap(~arm) + scale_y_reverse(expand = c(0, 0)) + scale_fill_manual(values = c("Moderate or severe" = orange, "None or mild" = "#dbe7f6")) +
       labs(title = "Infection at each visit, one row per patient", x = "Visit (white: no visit)", y = "Patients") +
       theme(axis.text.y = element_blank(), axis.line.x = element_blank()), "patients-1", 4.6)

# Observed shares and the GEE fit
arm <- read("repeated_by_arm"); arm$month <- months[arm$visit]; arm$arm <- arms[as.character(arm$new)]
fit <- read("repeated_predictions"); fit$arm <- arms[as.character(fit$new)]
save(ggplot(arm, aes(month, 100 * share, colour = arm)) + geom_line(data = fit, aes(time, 100 * gee), linetype = "dashed", linewidth = 0.8) +
       geom_line(linewidth = 1) + geom_point(size = 3) + scale_colour_manual(values = arm_colours) + scale_x_continuous(breaks = months) +
       scale_y_continuous(limits = c(0, 42), expand = c(0, 0)) +
       labs(title = "Observed share (solid) and GEE fit (dashed)", x = "Month", y = "Moderate or severe (%)"), "months-1", 3.6)

# Patients with a moderate or severe infection at the first visit
save(ggplot(arm, aes(month, 100 * share_if_moderate_or_severe_at_start, colour = arm)) + geom_line(linewidth = 1) + geom_point(size = 3) +
       scale_colour_manual(values = arm_colours) + scale_x_continuous(breaks = months) + scale_y_continuous(limits = c(0, 105), expand = c(0, 0)) +
       labs(title = "Patients with a moderate or severe infection at the start", x = "Month", y = "Still moderate or severe (%)"), "started-1", 3.6)

# Numbers: every column of the tables behind the page, one per row, with the table it comes from.
tables <- c("repeated_models", "repeated_predictions", "repeated_by_arm", "repeated_dropout", "month12")
numbers <- do.call(rbind, lapply(tables, function(name) {
  x <- read(name)
  is_key <- !vapply(x, is.numeric, logical(1)) | names(x) %in% c("time", "new", "visit")
  key <- if (any(is_key)) do.call(paste, c(lapply(names(x)[is_key], function(k) paste0(k, "=", x[[k]])), sep = ", ")) else rep("", nrow(x))
  do.call(rbind, lapply(names(x)[!is_key], function(k) data.frame(table = name, row = key, number = k, value = x[[k]])))
}))
write.csv(numbers, "outputs/readme_numbers.csv", row.names = FALSE)
