## Introduction
The code is for reproducing the numerical experiments and data example results in 'Recovery and Inference of Core-Periphery Structure in Directed Networks'.

## Files

| Location | Contents |
| --- | --- |
| `./source.R` | Shared functions for network generation, core-periphery (CP) detection, and inference. |
| `./simulation/detection/` | ROC simulations for Figures 3–4 and Figures S.1–S.11; accuracy simulations for Table S.2. Script names identify the corresponding figure or table. |
| `./simulation/inference/` | CP inference simulations for Figures 5–6, saved outputs, and a Python plotting script. |
| `./application/` | Faculty hiring data and `hiring-data-analysis.R` for Figures 1, 7–8 and Table 1. |

Figure 2 illustrates the method; Table S.1 lists the simulation settings used in the scripts for Figures S.7–S.9.

## Requirements

Use R with RStudio for the interactive analyses, and Python 3 for the inference plots. Install the required packages once:

```r
install.packages(c("irlba", "Matrix", "doParallel", "foreach",
                   "rstudioapi", "readr", "dplyr", "ggplot2", "igraph"))
```

```bash
python3 -m pip install numpy matplotlib
```

The interactive R scripts use the active RStudio editor file to set their working directory. Open the script you intend to run and make the path adjustments below before executing it.

## ROC simulations and detection accuracy

Open the desired script in `./simulation/detection/`. Change its initial `source("source.R")` call to:

```r
source("../../source.R")
```

Each ROC script contains instructions marked with `#'@` for changing the parameters that produce the **three columns** of the figure. Run the simulation and plotting blocks for each indicated setting, updating the plot titles accordingly. Each setting produces a sender panel and a receiver panel. To assemble all six panels in one graphics device, call `par(mfcol=c(2,3))` once before plotting the first pair, and do not reset it between settings.

For example, `fig3-er-Binary-diff-sparsity.R` uses `rho = 0.1, 0.08, 0.06`. In the Poisson sparsity scripts, the code's `p_val` equals `1 - p` in the paper; the inline comments specify the values. Keep `K = 100` for the reported number of replications.

For Table S.2, run `tableS2-er-Binary-missing-Pr.R` and `tableS2-er-Binary-all-P.R`. The final expressions give the accuracy results for the first and second columns, respectively.

## CP inference: Figures 5–6

**Quick plotting.** Run:

```bash
python3 ./simulation/inference/fig5-6-plots-cp-infer.py
```

This script contains the summary values from the saved simulation outputs and draws both figures quickly, without rerunning the simulations. It does not read the `.out` files automatically. The figures are displayed interactively; close the first window to proceed to the second if needed. Uncomment the `plt.savefig(...)` lines to save PDFs.

**Rerunning simulations.** The `n600/`, `n800/`, and `n1000/` directories correspond to network sizes 600, 800, and 1000. Each contains R scripts in `code/` for Binary, Poisson, and Beta edges. Scripts without `same-densy` generate the varying-density results for Figure 5; those with `same-densy` generate the equal-average-density results for Figure 6. The scripts use 1,000 replications and are intended for submission as HPC jobs.

Saved outputs are provided to avoid repeating the expensive simulations: see `n600/output/`, `n800/output/`, and `n1000/output/` (the last directory is spelled `putput` in this distribution). If you rerun or change the simulations, update the arrays in the Python plotting script with the new summaries.

## Faculty hiring data

The real-data analysis is in **`./application/`**. It contains adjacency matrices and institution metadata for computer science, business, and history, together with `hiring-data-analysis.R`.

Open `hiring-data-analysis.R` in RStudio. Replace its initial hard-coded `setwd(...)`, `source("source.R")`, and following `setwd(...)` lines with:

```r
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("../source.R")
```

Run the script's sections in order: computer science, business, then history. Later comparisons reuse results from earlier sections. The script includes self-contained instructions and labels such as `figure-1`, `figure-7`, `figure-8`, and `table-1` identifying the code for each result. Inspect p-values in the R console and export figures from the graphics device or RStudio's Plots pane.

## License

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

