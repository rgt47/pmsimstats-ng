## paper01-palette.R
##
## One name, color and line type for each profile in every figure of paper
## 01 (story-14, 2026-12-16), and one fill for each part of the treatment
## bias. Sourced by scripts 93 and 97.
PROFILE_NAMES <- c('Proportional', 'Decaying', 'Constant after first exposure', 'Mean shift')
PROFILE_COL <- setNames(c('#0072B2', '#009E73', '#D55E00', '#CC79A7'), PROFILE_NAMES)
PROFILE_LTY <- setNames(c('solid', 'longdash', 'dotted', 'dotdash'), PROFILE_NAMES)
PART_FILL <- c(Carryover = '#33415C', `Natural course` = '#E69F00', Placebo = '#999999')
DESIGN_NAMES <- c(Parallel = 'Parallel-group', `AB/BA` = 'AB/BA', Hybrid = 'Hybrid')
