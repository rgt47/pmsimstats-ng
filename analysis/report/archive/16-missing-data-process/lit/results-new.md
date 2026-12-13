## Bias of the interaction estimate by mechanism {#sec-ladder}

The previous sections concern means. We now ask how dropout changes the estimate of the biomarker-by-treatment interaction. We used the Hybrid design with 1,600 participants per replicate, so that the Monte Carlo error is small. Three seeds of 100 replicates gave 300 replicates per cell. A second run used the OL+BDC design with two seeds of 60 replicates, 120 per cell. The specification was `spec_arm('F', 0.25)` with a carryover half-life of 0.5 week and 30 percent of series incomplete (patient unit). The suffix s2 denotes a coefficient of 2 log odds per standard deviation in place of 1. The Hendrickson rows use the balanced and biased patterns of the corrected variant, with about 33 percent of series incomplete.

For each replicate, the complete data and the incomplete data come from the same draw. Each analysis is fitted to both. The bias is the mean of the difference between the two estimates, with the Monte Carlo standard error of that paired difference. It is the bias caused by missingness for that analysis. It is not bias against the true parameter, because the analyses are not unbiased for it even with complete data.

We report two analyses of the interaction coefficient with the baseline row. The first is a linear mixed model with a random intercept (a0b). The second adds a continuous-time AR(1) residual correlation (a1b). Four methods use the incomplete data. The available-case method fits the model to all observed rows. The complete-case method uses only participants with every visit. The oracle and estimated weights are inverse-probability weights from the true hazard and from a fitted logistic hazard (Section \@ref(sec-ipw)). The MMRM and a4b analyses were not included.

```{r ipw-table, echo = FALSE}
ib <- read.csv('data/missing-ipw-bias-summary.csv')
h <- ib[ib$design == 'Hybrid' & ib$model == 'a0b', ]
beta_h <- mean(h$beta_full[h$mech == 'mcar'])
mechs <- c('mcar', 'mar_baseline', 'mar_baseline_s2', 'mar_previous',
           'mar_previous_s2', 'mnar_current', 'mnar_current_s2', 'shared_br',
           'hendrickson_balanced', 'hendrickson_biased')
fmt <- function(m, meth) {
  r <- h[h$mech == m & h$method == meth, ]
  sprintf('%.2f (%.2f)', 1000 * r$bias, 1000 * r$mcse)
}
tab_ipw <- data.frame(
  Mechanism = gsub('_', ' ', mechs),
  `Available case` = vapply(mechs, fmt, '', meth = 'avail'),
  `Complete case` = vapply(mechs, fmt, '', meth = 'cc'),
  `Oracle weights` = vapply(mechs, fmt, '', meth = 'oracle'),
  `Estimated weights` = vapply(mechs, fmt, '', meth = 'ipw'),
  check.names = FALSE)
knitr::kable(tab_ipw, booktabs = TRUE, row.names = FALSE,
  caption = paste0('Bias of the interaction coefficient caused by dropout, ',
    'multiplied by 1,000, with the Monte Carlo standard error in ',
    'parentheses. Hybrid design, random-intercept mixed model, 300 ',
    'replicates of 1,600 participants. The coefficient with complete data ',
    'is ', sprintf('%.3f', beta_h), '.'))
```

```{r ipw-numbers, include = FALSE}
mx <- max(abs(h$bias))
cc_z <- h$z[h$method == 'cc' & h$mech == 'mar_previous_s2']
```

Four findings follow from Table \@ref(tab:ipw-table).

1. The effect of dropout on the interaction coefficient is small. The largest absolute bias is `r sprintf('%.4f', mx)`, against a coefficient of `r sprintf('%.3f', beta_h)`, which is about `r round(100 * mx / abs(beta_h))` percent. It is detectable only because the paired differences have small Monte Carlo error.
2. When dropout depends on the baseline or the previous outcome, the available-case analysis and the estimated weights are within about one Monte Carlo standard error of zero bias. The complete-case analysis is biased (`r sprintf('%.1f', cc_z)` standard errors for the previous outcome at strength 2). The estimated and oracle weights agree within their Monte Carlo errors. The observed history carries the cause in these mechanisms, and weights estimated from it do as well as the true hazard.
3. When dropout depends on the current outcome, the estimated weights do not remove the bias. At strength 2 the bias is 5.75 for available case, 4.82 for complete case and 6.16 for estimated weights (times 1,000). The observed history does not contain the cause. The oracle weights use the current outcome and remove the bias at strength 1 (0.11) but only part of it at strength 2 (2.43). The Hendrickson patterns, whose biased part depends on the current outcome, show biases of 0.8 to 1.4 for every method, and the differences among methods are within about one standard error.
4. For the latent patient effect, the available-case bias is negative and the complete-case bias is positive. The estimated weights remove part of the available-case bias. The observed history is a noisy proxy for the latent effect.

The a1b analysis gives the same pattern. The three seeds agree in sign for every cell with a standardized bias above 3 in absolute value. The oracle weights inflate the variance at strong dependence, because the true weights reach about 140. In `mar_baseline_s2` the empirical standard deviation of the coefficient was 24.6 for the oracle weights, against 17.1 (times 1,000) for the available-case analysis.

In the OL+BDC design the available-case analysis shows a bias of about $-1.7$ to $-2.7$ (times 1,000) under dependence on the previous outcome, where the Hybrid design shows none. A misspecified residual covariance in the random-intercept model is a plausible cause. We have not tested this explanation. The OL+BDC results rest on 120 replicates per cell and are the least precise finding.

## Inverse-probability weights {#sec-ipw}

The estimated weights come from one pooled person-period logistic model for the first missing visit, among participants observed at the previous visit. The covariates are a separate intercept for each visit that has an event, the baseline outcome, the biomarker, the treatment state at the visit and the previous outcome standardized within visit. The weight of an observed row is the inverse of the cumulative probability of having stayed observed. Weights are capped at the 0.99 quantile, and the cap and the share truncated are reported.

```{r ipw-trunc, echo = FALSE}
tr <- read.csv('data/missing-ipw-truncation.csv')
```

The cap truncated `r sprintf('%.1f', 100 * min(tr$share_trunc))` to `r sprintf('%.1f', 100 * max(tr$share_trunc))` percent of the weights across designs and mechanisms. The weights are used as precision weights in the mixed model, so the p values of the weighted analyses are not valid. We used them for bias only.

We deviated from a separate hazard fit at each visit. A separate fit has about two events per visit at 30 percent dropout and 70 participants. This reasoning is inferred from the event count and was not tested. We did not examine the behavior of the weights at 35 to 70 participants. All runs above use 1,600 or more.

The tests in the package check the weights directly. Under MCAR the within-visit coefficient of variation of the estimated weights is below 0.03. Under dependence on the previous outcome, the estimated weights correlate above 0.98 with the oracle weights. Weighting removes more than half of the bias of a last-visit mean under dependence on the baseline. Under strong dependence (2 log odds per standard deviation) the oracle weights reach 140, and the truncated estimated weights removed only part of the bias of a last-visit mean in a single check (complete-case $-7.3$, weighted $-3.3$ points, truth 71.3). Truncation at the 0.99 quantile trades variance for bias.

## Rejection rates without dropout at higher precision {#sec-script77}

The stored cells of the baseline-visit run (script 77 of paper 02) contain no dropout. They are complete-data Hybrid cells at $N = 70$, with $\rho \in \{0.5, 0.7, 0.9\}$, $c_{bm} \in \{0, 0.3\}$ and 1,000 trials each. We compared the complete-data rejection rates of two analyses with the corresponding gxn1 analyses at 2,500 replicates, so that the Monte Carlo standard error of a rate is at most 0.01.

```{r s77, include = FALSE}
q <- read.csv('data/missing-script77-reps2500.csv')
```

There were `r nrow(q)` comparisons. The mean difference (gxn1 minus stored) was `r sprintf('%.4f', mean(q$diff))`, the mean $z$ was `r sprintf('%.2f', mean(q$z))` and the standard deviation of $z$ was `r sprintf('%.2f', sd(q$z))`. One comparison had $|z|$ above 2 and none was above 3. The one comparison is A4 at $\rho = 0.5$ and $c_{bm} = 0$, with a stored rate of 0.036 and a gxn1 rate of 0.055 ($z = 2.58$). The gxn1 rate is at the nominal level. The stored rate is below it by 2.4 of its own standard errors, so we read the difference as noise in the stored draw. This is inferred. The other two stored analyses, which use a generated baseline visit, could not be compared, because gxn1 has no generated baseline visit.

## Figure 4 of Hendrickson et al. {#sec-figure4}

Figure 4 of Hendrickson et al. is a power heat map for five dropout patterns, not a table of dropout rates. It reports no realized dropout rates, so only power can be compared. We transcribed the printed cell values by hand from the figure. A transcription error is possible, and we did not check each cell a second time. The setting was the process of Hendrickson et al. (a compound-symmetry kernel, a constant cross-process correlation, a step rule and recursive carryover), their censoring variant, and a random-intercept mixed model, with 2,000 replicates per cell. Realized shares of incomplete series were 0.33 to 0.34 for the balanced, flat and biased patterns and 0.71 to 0.72 for high dropout.

```{r fig4, include = FALSE}
f4 <- read.csv('data/missing-figure4-published-reps2000.csv')
f4 <- f4[f4$n_ok > 0, ]
k4 <- paste(f4$design, f4$N, f4$c_bm, f4$carryover)
b4 <- f4[f4$censor == 'none', ]
kb <- paste(b4$design, b4$N, b4$c_bm, b4$carryover)
f4$pub0 <- b4$power_pub[match(k4, kb)]
f4$new0 <- b4$power_new[match(k4, kb)]
s4 <- f4[f4$censor != 'none' & !is.na(f4$pub0) & f4$pub0 >= 0.30, ]
s4$dpub <- s4$power_pub - s4$pub0
s4$dnew <- s4$power_new - s4$new0
ag4 <- aggregate(cbind(dpub, dnew) ~ censor, s4, mean)
ag4 <- ag4[match(c('balanced', 'biased', 'flat', 'high'), ag4$censor), ]
```

Only 90 of the 140 cells could be run. The process of Hendrickson et al. cannot be built at $c_{bm} = 0.6$ in the Hybrid, OL+BDC and CO designs without repairing a non-positive-definite covariance matrix, and gxn1 refuses the repair. All cells with carryover in the second panel fail for the same reason. The 90 cells run are $c_{bm} \in \{0, 0.3\}$ in all four designs and $c_{bm} = 0.6$ in OL.

Power agrees with the printed values. The correlation over the `r nrow(f4)` cells is `r sprintf('%.3f', cor(f4$power_pub, f4$power_new))`. The mean difference (gxn1 minus printed) is `r sprintf('%.3f', mean(f4$diff))`, with `r sprintf('%.3f', mean(f4$diff[f4$c_bm == 0]))` in the null cells and `r sprintf('%.3f', mean(f4$diff[f4$c_bm > 0]))` in the power cells. There are `r sum(abs(f4$z) > 2)` cells with $|z|$ above 2 and `r sum(abs(f4$z) > 3)` above 3. The printed values come from 500 replicates, so their standard error is up to 0.022.

The part that concerns this paper is the effect of the dropout patterns. Table \@ref(tab:fig4-table) gives the mean change in power from no dropout in the 28 power cells where the printed no-dropout power is at least 0.30.

```{r fig4-table, echo = FALSE}
t4 <- data.frame(
  Pattern = c('Balanced', 'More of biased', 'More of flat', 'High dropout'),
  `Printed` = sprintf('%.3f', ag4$dpub),
  `gxn1` = sprintf('%.3f', ag4$dnew), check.names = FALSE)
knitr::kable(t4, booktabs = TRUE, row.names = FALSE,
  caption = paste0('Mean change in power from no dropout, 28 power cells ',
    'with printed no-dropout power of at least 0.30. The correlation of ',
    'the 28 changes between the two sources is ',
    sprintf('%.2f', cor(s4$dpub, s4$dnew)), '.'))
```

The patterns are reproduced in their effect. Balanced, flat and biased dropout, with about one third of series incomplete, cost about 0.09 to 0.10 in power. High dropout costs about 0.24.

The gxn1 power is about 0.03 lower in the power cells, and we did not find the cause. It is largest for OL+BDC at $c_{bm} = 0.3$ ($-0.061$) and for OL at $c_{bm} = 0.6$ ($-0.058$). The candidates are untested. The printed analysis was described as an MMRM, and our analysis is a random-intercept mixed model. The printed figure used extracted parameter objects, and we used the stored parameters of the published process. A separate run with the refined process of this series gives much lower power and is not comparable with the printed figure, because the refined process differs from the one that produced it.
