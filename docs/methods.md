# Reconciling relative free energies across a network of transformations

Can all reported free-energy changes arise from one set of node potentials? Fix a reference potential to zero, whiten the signed incidence matrix by edge uncertainties and solve by singular value decomposition. The residual sum of squares is a chi-square statistic under independent Gaussian measurement errors with known variances.

## Mathematical model

$$
\mathrm{Var}(y_e-x_e\hat v_{-e})=s_e^2+x_e C_{-e} x_e^\top
$$

Take A→B = 1, B→C = 1 and A→C = 3 with unit standard deviations. The closure error is 1. Its variance is 3 under independence, giving chi-square 1/3. With A fixed at zero the least-squares potentials are B = 4/3 and C = 8/3. Removing any one edge leaves a path, yet the triangle alone cannot assign blame.

## Input contract

Each edge holds source, destination, observed destination minus source, and its positive standard deviation. Use one energy unit throughout. Parallel edges are independent measurements. The input must form one connected graph. The reference node fixes the arbitrary energy origin.

Read the [complete JSON fixture](../examples/input.json) alongside the [input handling code](../cycleclosure/model.py). Keep the fixture order when comparing the saved output. If a data transformation changes units, document the conversion before fitting or replaying the model.

## Why this validation design

Remove each edge in turn and predict it from the remaining network. Combine predictive and measurement variances before standardizing. A bridge has no independent check. Large discrepancies implicate a cycle, and do not by themselves identify a faulty measurement.

Begin with bridge status. A bridge can have a tiny fitted residual simply because there is no competing constraint. Next examine the signed leave-one-out score. Its denominator includes uncertainty in the alternate route, which grows as information is removed.

## Cost and failure modes

The edge diagnostic repeats a dense factorization for each observation. The covariance experiment assumes a known full-rank noise model. Estimating that covariance from the same few cycles would change the calibration problem.

Edge errors often share simulation inputs. Ignoring such correlations can distort uncertainty. A tree has zero closure degrees of freedom even if its measurements are poor. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

[Study protocol](experiment.md) · [Cross-language verification](verification.md)
