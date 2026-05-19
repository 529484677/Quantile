# Reproduce computational results in "Quantile regression for censored data with a cure fraction"

## 1. Description 

The paper investigates a novel inference procedure for quantile regression models to analyze survival data with a cure fraction. A two-component mixture cure model is used, in which the cure fraction follows a logistic model and the uncured individuals follow a linear quantile regression model. We propose a loss function based on the weight function that redistributes the weight of censored observations and the weight function that accounts for the latent cure status. The minimization of this loss function leads to a computationally simple estimation procedure for quantile regression parameters.

## 2. Requirement

This project uses R and R packages for data analysis.

#### (1) R version

R version 4.5.1

Download R from https://www.r-project.org/.

#### (2) R Package, Version and Library

The R packages and their versions used in this project are given as follows:

| Package      | Version |
| ------------ | ------- |
| `quantreg`   | 6.1     |
| `maxLik`     | 1.5-2.1 |
| `np`         | 0.60-18 |
| `nleqslv`    | 3.3.5   |
| `bootstrap`  | 2019.6  |
| `foreach`    | 1.5.2   |
| `doParallel` | 1.0.17  |
| `readxl`     | 1.4.5   |
| `Formula`    | 1.2-5   |
| `here`       | 1.0.2   |
| `survival`   | 3.6-4   |

All packages are loaded from the standard R library environment. The used libraries are given as follows:

```
library(quantreg)
library(maxLik)
library(np)
library(nleqslv)
library(bootstrap)
library(foreach)
library(doParallel)
library(readxl)
library(Formula)
library(here)
library(survival)
```

## 3. Replication of the Results in Simulation Studies

The reproducibility materials include a **New Method** folder and a **Reproducibility** folder.

- The **New Method** folder contains the code implementing the proposed new method. Users can run all code in the script `New method.R` to directly obtain results from the new method.
- The **Reproducibility** folder contains Figure 1, Figure 2, Table 1,..., and Table S24 subfolders, which correspond directly to the results presented in Figure 1, Figure 2, Table 1, ..., Table S24 in the paper. For example, users can run all code in `New method at tau 0.25.R` of the `Table 1` subfolder to directly reproduce the results of the new method reported in Table 1. The corresponding output results have been provided in the `.csv` file. The scripts `cqr.R`, `GetEst.R`, and `SIR.R` in the `Shared Functions` subfolder contain necessary supporting functions, which are automatically loaded when `New method at tau 0.25.R` is executed.

## 4. Replication of the Results in Data Example

#### (1) Summary

In Data example, the purpose of the study is to assess the effects of covariates on the quantiles of the failure time for breast cancer patients. The failure time is the log-transformed time between initial diagnosis of breast cancer and death from breast cancer. The covariates include age at diagnosis, tumor size, surgery (yes versus no), ER status (ER+ versus ER-) and PR status (PR+ versus PR-).  The breast cancer data is obtained from the Surveillance, Epidemiology, and End Results (SEER) database. The regression results of the breast cancer data are reported in Table 4 for the quantile regression model and in Table S24 in the Supplementary Materials for the logistic regression model.   

We generate a synthetic dataset that mimics the features of the real dataset.  The variables in the synthetic dataset are the same as those in the real dataset. To construct the synthetic data, we added the independent noise $\epsilon \sim N(0,1)$ to each patient's failure time, age at diagnosis, and tumor size.

#### (2) Data Dictionary

Time: log-transformed time between initial diagnosis of breast cancer and death from breast cancer.

Delta: censoring indicator $I(T\leq C)$, 1 = event occurrence, 0 = censored observation.

Age: patient age at at diagnosis.

Size: tumor size.

Surgery: binary indicator,1 = received surgery, 0 = no surgery performed.

ER: estrogen receptor status, 1 = ER-positive, 0 = ER-negative.

PR: progesterone receptor status, 1 = PR-positive, 0 = PR-negative.

#### (3) Result Replication

Users can reproduce the results in Table 4 of the paper by running the script `Table 4.R` in the Table 4 subfolder. Similarly, the results in Table S24 in the Supplementary Materials can be reproduced by running `Table S24.R` in the Table S24 subfolder.  

Users can reproduce the results in Figure 1 and Figure 2  of the paper by running the script `Figure 1.R` in the Figure 1 subfolder and the script `Figure 2.R` in the Figure 2 subfolder, respectively. 

Users can run `SyntheticData.R` and `Plot.R` in the SyntheticData subfolder to obtain the results for the synthetic dataset. 

Running results from these R scripts have been provided in the subfolders.

### 5. Runtime

All computations are performed on a server equipped with two AMD EPYC CPUs  (2 × 128 cores) and 768 GB of RAM.  The runtime of the proposed New method for the data example using a single core is approximately 11.9 minutes. In simulation studies with parallel computation based on 100 cores, the runtime of the proposed New method is approximately 15.9 minutes for $n=400$, and 1.11 hours for $n=800$.

