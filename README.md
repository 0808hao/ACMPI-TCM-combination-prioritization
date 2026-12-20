# ACMPI

**Multilayer prioritization of anchored compound combinations**

[Download the R package (v1.3.0)](https://github.com/0808hao/ACMPI-TCM-combination-prioritization/releases/download/v1.3.0/ACMPI_1.3.0.tar.gz) · [Release notes](https://github.com/0808hao/ACMPI-TCM-combination-prioritization/releases/tag/v1.3.0) · [Original scripts (v1.0.0)](https://github.com/0808hao/ACMPI-TCM-combination-prioritization/releases/tag/v1.0.0)

ACMPI ranks candidate partners for a fixed anchor compound. It evaluates how adding each partner changes network proximity and pathway similarity to a disease module. It reports formulation compatibility separately.

## Installation

Use R 4.1.0 or later. Run the following in a fresh R session to install the versioned source package directly from GitHub Releases.

```r
url <- "https://github.com/0808hao/ACMPI-TCM-combination-prioritization/releases/download/v1.3.0/ACMPI_1.3.0.tar.gz"
install.packages(url, repos = NULL, type = "source")
library(ACMPI)
packageVersion("ACMPI")
```

For offline installation, download `ACMPI_1.3.0.tar.gz` from **Assets** and run `install.packages(file.choose(), repos = NULL, type = "source")` in an interactive R session. Select the downloaded file without unpacking it.

The `Stage*.R` files in the repository root belong to the original workflow. GitHub’s automatic **Source code** downloads contain a repository snapshot. Use the named R package asset above for version 1.3.0.

## Run the example

```r
library(ACMPI)
inputs <- acmpi_example()
fit <- do.call(acmpi_run, inputs)

fit$screen[, c("disease", "registered", "joint", "positive_both", "follow_up")]
fit$assessment[, c("disease", "compound", "distance_gain", "pathway_gain",
                   "mechanism_rank", "decision")]
```

The example uses synthetic data. It returns ten partner–disease rows across two example diseases. A run can finish successfully with no pairs meeting all follow-up criteria.

## Interpret the output

| Output | What it shows |
| --- | --- |
| `fit$screen` | Counts of registered, evaluable and selected partners by disease. |
| `fit$assessment` | Network and pathway gains, the adjusted added-target test, joint rank, decision and reasons for each pair. |
| `fit$formulation` | Formulation descriptors and any supplied observations. |
| `fit$gaps` | Evidence gaps that limit evaluation. |
| `fit$settings` | Parameter values for the run. |

A positive `distance_gain` means that the combined target set is closer to the disease module than the anchor alone. The mechanism score averages the fractional ranks of the two gains among partners evaluable on both layers within a disease. Follow-up also requires supporting evidence. A high rank alone does not establish synergy or efficacy.

## Use your own data

Start with `?acmpi_prepare_input` and `?acmpi_run` for the required fields and settings. Disease-specific analyses require study inputs such as target records, disease genes, network edges, pathway annotations and a gene background. The package includes a synthetic example. Reproducing the study results requires the study data and analysis settings.

## License

MIT. See [LICENSE](LICENSE).
