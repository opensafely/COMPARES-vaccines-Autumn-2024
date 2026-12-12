This document provides text to use when requesting file releases in Airlock. Putting this text in the repo makes it accessible via Airlock, avoiding the need for typing context directly.

The document is organised into release groups, including context for each file group and the statistical disclosure control applied. 

If one-off releases that deviate from this structure are requested, the text can be copied and modified as required.

# Suggested release groups

Cohort characteristics, Baseline balance, Contrasts

### Context

This study compares the Pfizer and Moderna COVID-19 vaccines deployed during the 2024 Autumn/Winter vaccination campaign in England. All adults vaccinated with a Covid-19 vaccine during the campaign are selected. Exclusion criteria are applied, then balancing weights are obtained using exact/caliper matching or propensity weighting. These balancing weights are applied to each vaccine group to generate cumulative incidence curves using Aalen-Johansen or pooled logistic regression estimators. Finally, the cumulative incidences are compared using differences and ratios. The procedure is applied for multiple outcomes and population subgroups then results are combined into a set of files for release.

### SDC

All patient have be rounded as follows: values between 1 and 5 are rounded down to zero. Values of 6 or higher are rounded to the nearest 10. Zeroes will remain zero. 

Proportions are calculated using rounded numerator and denominator values. 

Other numeric summaries of groups of people (means, quantiles, person-time sums, incidence rates, etc) are redacted if the size of the group is 5 or fewer.

For cumulative incidence rates, the _cumulative_ counts of outcome events, censoring events, and competing events, and the count of people at-risk, are rounded to the nearest 10, daily counts are rederived from these cumulative counts, and cumulative incidence rates and confidence intervals are calculated from these rounded values. 

Pooled logistic regression models are not run if the number of outcome events is 5 or fewer. Otherwise, models are fitted and, if successful, the output from pooled logistic regression models are unmodified.
