library(mgcv)
library(ggplot2)

co2 <- as.data.frame(datasets::CO2)
co2$Plant <- factor(co2$Plant, ordered = FALSE)
co2$group <- interaction(co2$Type, co2$Treatment)

head(co2)
levels(co2$group)
nrow(co2)
length(unique(co2$Plant))
sort(unique(co2$conc))

linear_col <- "#386C9B"
smooth_col <- "#A74A28"
treatment_cols <- c(nonchilled = "#B5512E", chilled = "#147B82")
x_lab <- "CO₂ concentration"
y_lab <- "CO₂ uptake (µmol m⁻² s⁻¹)"
theme_tutorial <- theme_minimal(base_size = 12) + theme(legend.position = "top")

grid <- data.frame(conc = 
                     seq(min(co2$conc), max(co2$conc), 
                         length.out = 200),
                   Plant = co2$Plant[1])

ggplot(co2, aes(conc, uptake, colour = Treatment)) +
  geom_line(aes(group = Plant), alpha = 0.65) +
  geom_point(size = 2) +
  facet_wrap(~ Type) +
  scale_colour_manual(values = c(nonchilled = "#B5512E", chilled = "#147B82")) +
  labs(x = "CO₂ concentration", y = "CO₂ uptake (µmol m⁻² s⁻¹)",
       colour = "Treatment") +
  theme_minimal(base_size = 12) + theme(legend.position = "top")

m_linear <- gam(uptake ~ conc + s(Plant, bs = "re"),
                data = co2, method = "REML")

grid$linear <- predict(
  m_linear,
  newdata = grid,
  type = "response",
  exclude = "s(Plant)"
)

m_smooth <- gam(uptake ~ s(conc, k = 6) + s(Plant, bs = "re"),
                data = co2, method = "REML")

p_smooth <- predict(
  m_smooth,
  newdata = grid,
  type = "response",
  se.fit = TRUE,
  exclude = "s(Plant)"
)

grid$smooth <- as.numeric(p_smooth$fit)
grid$lower <- grid$smooth - 1.96 * p_smooth$se.fit
grid$upper <- grid$smooth + 1.96 * p_smooth$se.fit

ggplot(co2, aes(conc, uptake)) +
  geom_point(colour = "grey50", alpha = 0.5) +
  geom_ribbon(data = grid, aes(x = conc, ymin = lower, ymax = upper),
              inherit.aes = FALSE, fill = smooth_col, alpha = 0.16) +
  geom_line(data = grid, aes(conc, linear, colour = "Linear"),
            linewidth = 1.1, inherit.aes = FALSE) +
  geom_line(data = grid, aes(conc, smooth, colour = "GAM"),
            linewidth = 1.2, inherit.aes = FALSE) +
  scale_colour_manual(values = c(Linear = linear_col, GAM = smooth_col)) +
  geom_rug(sides = "b", alpha = 0.25) +
  labs(x = x_lab, y = y_lab, colour = NULL) + theme_tutorial


lambda <- unname(m_smooth$sp["s(conc)"])

m_strong <- gam(
  uptake ~ s(conc, k = 6) +
    s(Plant, bs = "re"),
  data = co2,
  method = "REML",
  sp = c(lambda * 100, -1)
)

summary(m_smooth)$s.table
co2$resid_common <- residuals(m_smooth, type = "response")
ggplot(co2, aes(conc, resid_common, colour = Treatment)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(size = 2, alpha = 0.75) +
  facet_wrap(~ Type) + scale_colour_manual(values = treatment_cols) +
  labs(x = x_lab, y = "Residual uptake", colour = "Treatment") +
  theme_tutorial

set.seed(2026) 
gam.check(m_smooth)

m_common_group <- gam(
  uptake ~ group + s(conc, k = 6) + s(Plant, bs = "re"),
  data = co2, method = "REML"
)

m_group <- gam(
  uptake ~ group + s(conc, by = group, k = 6) +
    s(Plant, bs = "re"),
  data = co2, method = "REML"
)

group_grid <- expand.grid(
  conc = seq(min(co2$conc), max(co2$conc), length.out = 200),
  Type = levels(co2$Type),
  Treatment = levels(co2$Treatment)
)

group_grid$group <- interaction(group_grid$Type, group_grid$Treatment)

group_grid$Plant <- co2$Plant[1]

p <- predict(m_group, group_grid,
             se.fit = TRUE, exclude = "s(Plant)")

group_grid$fit <- p$fit
group_grid$lower <- p$fit - 1.96 * p$se.fit
group_grid$upper <- p$fit + 1.96 * p$se.fit

group_grid$common <- predict(
  m_common_group, group_grid,
  exclude = "s(Plant)")

ggplot() +
  geom_point(data = co2, aes(conc, uptake, colour = Treatment), alpha = 0.45) +
  geom_ribbon(data = group_grid, aes(conc, ymin = lower, ymax = upper,
                                     fill = Treatment), alpha = 0.14) +
  geom_line(data = group_grid, aes(conc, common, colour = Treatment),
            linetype = "dashed", linewidth = 0.8) +
  geom_line(data = group_grid, aes(conc, fit, colour = Treatment), linewidth = 1.15) +
  facet_wrap(~ Type) +
  scale_colour_manual(values = treatment_cols) + scale_fill_manual(values = treatment_cols) +
  labs(x = x_lab, y = y_lab, colour = "Treatment", fill = "Treatment") + theme_tutorial
