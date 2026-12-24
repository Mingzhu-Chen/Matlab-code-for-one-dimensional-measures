# Matlab-code-for-one-dimensional-measures
# Understanding the Geometry of High Dimensional Bayesian Inference via Projected One-Dimensional Measures

This repository provides the MATLAB source code accompanying the following paper:

**Understanding the geometry of high dimensional Bayesian inference via projected one-dimensional measures**

Binbin Li, Mingzhu Chen, Sin-Chi Kuok, Zihan Liao, and Armen Der Kiureghian.

*Probabilistic Engineering Mechanics*, 2026, 104116.

DOI: https://doi.org/10.1016/j.probengmech.2026.104116

## 1. Related Open-Source Codes

The sampling algorithms and finite element modeling procedures used in this study are based on the publicly available implementations associated with the following publications.

### Subset Simulation (SuS)

The implementation of SuS is available in the open-source code accompanying the paper:

*From likelihood to limit state: a reliability-inspired framework for Bayesian evidence estimation and high-dimensional sampling.*

### Sequential Multiple Importance Sampling (SeMIS)

The implementation of SeMIS is available in the open-source code accompanying the paper:

*Sequential multiple importance sampling for robust and efficient (possibly high-dimensional) reliability estimation.*

### Finite Element Modeling

The finite element modeling procedure for the eight-story shear-type building is available in the open-source code accompanying the paper:

*A hierarchical Bayesian approach for time-varying (possible multiple setups) finite element model updating.*

## 2. Main MATLAB Scripts

### `normal_8plus16plus8_semis.m`

This is the main script for Bayesian finite element model updating of the eight-story shear-type building using SeMIS.

Only Case 15, which consists of 32 updating parameters, is provided as a representative example. The remaining parameterization cases can be implemented by modifying the corresponding parameter grouping schemes according to Table 1 of the paper.

### `Numericalexample.m`

This script implements the numerical example presented in the paper to illustrate the proposed geometric diagnostic framework for high-dimensional Bayesian inference.

### `clustered.m`

This script performs posterior sample clustering using the hierarchical density-based spatial clustering of applications with noise (HDBSCAN) algorithm and evaluates the parameter-wise effective dimensions before and after clustering.

The script corresponds to the clustering and effective dimension analyses presented in Figs. 14 and 15 of the paper.

### `Global_identifiability_check.m`

This script computes the posterior weight function (PWF) and examines the distributions of posterior samples in the W-coordinate for global identifiability diagnostics.

The script corresponds to Fig. 12 of the paper.

## 3. Usage

The MATLAB scripts provided in this repository are intended to facilitate the reproduction of the numerical and experimental results presented in the paper.

For the eight-story shear-type building example, Case 15 is provided as a representative implementation. Users interested in reproducing other parameterization cases can modify the corresponding parameter configurations according to the descriptions and grouping schemes provided in the paper.

For further details on the theoretical formulation, sampling algorithms, finite element modeling, and posterior geometric diagnostics, please refer to the original publications.

## 4. Citation

If you use the code in this repository for your research, please cite the following paper:

Li, B., Chen, M., Kuok, S.-C., Liao, Z., and Der Kiureghian, A. (2026). Understanding the geometry of high dimensional Bayesian inference via projected one-dimensional measures. *Probabilistic Engineering Mechanics*, 104116.

https://doi.org/10.1016/j.probengmech.2026.104116

Please also cite the corresponding original publications when using the SuS, SeMIS, or finite element modeling implementations.
