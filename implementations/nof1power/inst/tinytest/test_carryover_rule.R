library(tinytest)

td <- data.frame(
  on_drug = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
  tsd = c(0, 1, 2, 0, 1, 2)
)
m <- c(2, 0, 0, 3, 0, 0)

anch <- nof1power::apply_carryover_to_component(
  m, td, halflife = 1, rule = 'anchored'
)
expect_equal(anch, c(2, 1, 0.5, 3, 1.5, 0.75),
             info = 'anchored: last on-drug mean times decay once')

comp <- nof1power::apply_carryover_to_component(
  m, td, halflife = 1, rule = 'compounding'
)
expect_equal(comp[2:3], c(1, 0.25),
             info = 'compounding: previous adjusted mean times decay')

expect_equal(
  nof1power::apply_carryover_to_component(m, td, halflife = 1),
  comp, info = 'default rule is compounding'
)
expect_equal(
  nof1power::apply_carryover_to_component(
    m, td, halflife = 0, rule = 'anchored'
  ),
  m, info = 'half-life 0 leaves the means unchanged'
)
expect_error(
  nof1power::apply_carryover_to_component(
    m, td, halflife = 1, rule = 'recursive'
  ),
  info = 'unknown rule is refused'
)

td0 <- td
td0$on_drug <- FALSE
expect_equal(
  nof1power::apply_carryover_to_component(
    m, td0, halflife = 1, rule = 'anchored'
  ),
  m, info = 'no earlier on-drug timepoint, no carryover'
)
