# run_survey.R
# Entry point for the EggaNord randomised survey route generator.
#
# Usage:
#   Open this project in Positron / RStudio and run this file, or:
#   Rscript run_survey.R
#
# newmode = 0  : use all default parameter values (non-interactive)
# newmode = 1  : interactive prompts to adjust parameters before running

library(here)
library(pracma)

# Source all functions in dependency order
source(here("R", "lb2xy.R"))
source(here("R", "xy2lb.R"))
source(here("R", "enruninput.R"))
source(here("R", "Trawlposcreate.R"))
source(here("R", "zigzagrevnewx.R"))
source(here("R", "zigzagbatchrevx.R"))
source(here("R", "stratcumnew.R"))
source(here("R", "indcreate.R"))
source(here("R", "travsalex.R"))
source(here("R", "mindist.R"))
source(here("R", "subindout.R"))
source(here("R", "zigzagrectxrev.R"))
source(here("R", "data2tablenew.R"))
source(here("R", "substratcsvstore.R"))
source(here("R", "acstrat2csv.R"))
source(here("R", "enrunelvarfinal.R"))

# Ensure output directory exists
dir.create(here("output"), showWarnings = FALSE)

# Run the survey design
# Set newmode = 1 to interactively adjust strata counts, dsnm, dypmax, etc.
enrunelvarfinal(newmode = 0)
