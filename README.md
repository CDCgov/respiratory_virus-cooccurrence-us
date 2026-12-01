# Co-occurrence of COVID-19, influenza, and respiratory syncytial virus in the United States, 2022–2026

[![License](https://img.shields.io/badge/license-Apache_2.0_license-brightgreen)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/CDCgov/respiratory_virus-cooccurrence-us)](https://github.com/CDCgov/respiratory_virus-cooccurrence-us/stargazers)

## Overview

This repository contains the code required to reproduce the results from the study Chan et al. 2026.

For this analysis, we use emergency department visit data from the National Syndromic Surveillance Program (NSSP) and laboratory test positivity data from the National Respiratory and Enteric Virus Surveillance System (NREVSS) for the 2022/2023 through 2025/2026 seasons. The analysis includes visualization of weekly activity, comparison of peak timing, lagged correlation analysis with bootstrap confidence intervals, and spatial autocorrelation analysis.

State-level NSSP data are also analyzed using Bayesian models fitted with R-INLA. The modeling workflow includes comparison of candidate models using the widely applicable information criterion (WAIC) and Shapley decomposition of WAIC improvement.

### Running the code

The script `0_main.R` executes the analysis workflow, including data retrieval and preparation, visualization, lagged correlation analysis, spatial autocorrelation analysis, and Bayesian modeling. Run this script with the repository root as the working directory:

```r
source("0_main.R")
```

The analysis scripts perform the following steps:

- `1-load_data-nssp.R` downloads and prepares NSSP emergency department visit data.
- `1-load_data-nrevss.R` downloads and prepares NREVSS laboratory test positivity data.
- `1-plot_data.R` generates time-series plots and compares peak timing.
- `2-correlation_analysis.R` estimates lagged correlations, bootstrap confidence intervals, and spatial autocorrelation.
- `3-glmm-univariate.R` fits Bayesian models, selects models, and calculates Shapley contributions based on WAIC improvement.
- `fig_shapefiles.R` prepares map geometries from the supplied shapefiles.
- `fig_nb.R` defines spatial neighborhood weights and generates neighborhood plots.

The required R packages are `tidyverse` (including `dplyr`, `ggplot2`, `purrr`, `readr`, and `tidyr`), `jsonlite`, `httr`, `MMWRweek`, `tidycensus`, `boot`, `ragg`, `sf`, `spdep`, `reshape2`, `patchwork`, `scales`, and `INLA`. The scripts also use `parallel` and `stats`, which are included with R. Install these packages and their dependencies before running the analysis. Installation instructions for INLA are available from the [R-INLA project](https://www.r-inla.org/download/index.html).

Internet access is required to retrieve the surveillance data. The Bayesian modeling step uses parallel processing.

Figures and results tables are saved in `figure-temp/`. This folder is deleted and recreated whenever `0_main.R` is run.

### Data sharing statement

The NSSP emergency department visit data analyzed in this study are publicly available through the [CDC data portal](https://data.cdc.gov/Public-Health-Surveillance/NSSP-Emergency-Department-Visit-Trajectories-by-St/rdmq-nq56/about_data).

The NREVSS laboratory test positivity data analyzed in this study are publicly available through CDC datasets for [national respiratory virus test positivity](https://data.cdc.gov/Public-Health-Surveillance/Percent-of-Tests-Positive-for-Viral-Respiratory-Pa/seuz-s2cv/about_data), [COVID-19 test positivity](https://data.cdc.gov/Laboratory-Surveillance/Percent-Positivity-of-COVID-19-Nucleic-Acid-Amplif/gvsb-yw6g/about_data), [RSV test positivity](https://data.cdc.gov/Laboratory-Surveillance/Percent-Positivity-of-Respiratory-Syncytial-Virus-/3cxc-4k8q/about_data), and [FluView Interactive](https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html).

All analyses were performed using R version 4.5.2. The R scripts supporting the findings of this study are accessible on [GitHub](https://github.com/CDCgov/respiratory_virus-cooccurrence-us).

The scripts retrieve surveillance data when run; subsequent revisions to the source data may change the results.

### Disclaimer

The conclusions, findings, and opinions expressed by authors contributing to this article do not necessarily reflect the official position of the U.S. Department of Health and Human Services, the Public Health Service, the Centers for Disease Control and Prevention, or the authors' affiliated institutions.

### Contact information

**Louis Yat Hin Chan, PhD, MSc**  
CDC Steven M. Teutsch Prevention Effectiveness (PE) Fellow – Analytics and Modeling Track, Class of 2023  
Applied Research and Modeling (ARM) Team  
Epidemiology and Prevention Branch (EPB)  
Influenza Division (ID)  
National Center for Immunization and Respiratory Diseases (NCIRD)  
Centers for Disease Control and Prevention (CDC)

Work address: 1600 Clifton Road, Atlanta, GA 30329  
Work email: <LouisChan@cdc.gov>

## Public Domain Standard Notice

This repository constitutes a work of the United States Government and is not
subject to domestic copyright protection under 17 USC § 105. This repository is in
the public domain within the United States, and copyright and related rights in
the work worldwide are waived through the [CC0 1.0 Universal public domain dedication](https://creativecommons.org/publicdomain/zero/1.0/).
All contributions to this repository will be released under the CC0 dedication. By
submitting a pull request you are agreeing to comply with this waiver of
copyright interest.

## License Standard Notice

The repository utilizes code licensed under the terms of the Apache Software
License and therefore is licensed under ASL v2 or later.

This source code in this repository is free: you can redistribute it and/or modify it under
the terms of the Apache Software License version 2, or (at your option) any
later version.

This source code in this repository is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the Apache Software License for more details.

You should have received a copy of the Apache Software License along with this
program. If not, see http://www.apache.org/licenses/LICENSE-2.0.html

The source code forked from other open source projects will inherit its license.

## Privacy Standard Notice

This repository contains only non-sensitive, publicly available data and
information. All material and community participation is covered by the
[Disclaimer](https://github.com/CDCgov/template/blob/main/DISCLAIMER.md)
and [Code of Conduct](https://github.com/CDCgov/template/blob/main/code-of-conduct.md).
For more information about CDC's privacy policy, please visit [http://www.cdc.gov/other/privacy.html](https://www.cdc.gov/other/privacy.html).

## Contributing Standard Notice

Anyone is encouraged to contribute to the repository by [forking](https://help.github.com/articles/fork-a-repo)
and submitting a pull request. (If you are new to GitHub, you might start with a
[basic tutorial](https://help.github.com/articles/set-up-git).) By contributing
to this project, you grant a world-wide, royalty-free, perpetual, irrevocable,
non-exclusive, transferable license to all users under the terms of the
[Apache Software License v2](http://www.apache.org/licenses/LICENSE-2.0.html) or
later.

All comments, messages, pull requests, and other submissions received through
CDC including this GitHub page may be subject to applicable federal law, including but not limited to the Federal Records Act, and may be archived. Learn more at [http://www.cdc.gov/other/privacy.html](http://www.cdc.gov/other/privacy.html).

## Records Management Standard Notice

This repository is not a source of government records, but is a copy to increase
collaboration and collaborative potential. All government records will be
published through the [CDC web site](http://www.cdc.gov).

## Additional Standard Notices

Please refer to [CDC's Template Repository](https://github.com/CDCgov/template) for more information about [contributing to this repository](https://github.com/CDCgov/template/blob/main/CONTRIBUTING.md), [public domain notices and disclaimers](https://github.com/CDCgov/template/blob/main/DISCLAIMER.md), and [code of conduct](https://github.com/CDCgov/template/blob/main/code-of-conduct.md).
