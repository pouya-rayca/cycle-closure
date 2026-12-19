# Cycle Closure

Reconcile noisy molecular free-energy differences with weighted graph inference and independent cycle checks.

## Research question

Can all reported free-energy changes arise from one set of node potentials? Fix a reference potential to zero, whiten the signed incidence matrix by edge uncertainties and solve by singular value decomposition. The residual sum of squares is a chi-square statistic under independent Gaussian measurement errors with known variances.

## Run an experiment

Use Python 3.11 or 3.12. The example runs locally without API keys or a network connection after installation.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test]'
cycle-closure examples/input.json
python -m pytest -q
```

[Input fixture](examples/input.json) · [Example output](examples/report.json) · [Implementation](cycleclosure/model.py)

## Data and interpretation

Each edge holds source, destination, observed destination minus source, and its positive standard deviation. Use one energy unit throughout. Parallel edges are independent measurements. The input must form one connected graph. The reference node fixes the arbitrary energy origin.

## Scope

Edge errors often share simulation inputs. Ignoring such correlations can distort uncertainty. A tree has zero closure degrees of freedom even if its measurements are poor. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

## Validation study

Audit redundant edges with leave-one-out predictions. Remove each edge in turn and predict it from the remaining network. Combine predictive and measurement variances before standardizing. A bridge has no independent check. Large discrepancies implicate a cycle, and do not by themselves identify a faulty measurement.

See the [analysis](cycleclosure/audit.py) and [regression cases](tests/test_audit.py). The command includes these results under `audit`.

## Reproduce the experiment

**Check uncertainty calibration under correlated edge errors**

In a four-node network, simulate noise from independent edge measurements and shared node offsets. The latter cancel around every cycle. Compare nominal 95% coverage from diagonal weighting with generalized least squares after Cholesky whitening. The simulated covariance is known by construction.

```sh
python -m cycleclosure.experiment
```

[Experiment code](cycleclosure/experiment.py) · [Recorded results](examples/experiment.json) · [Checks](tests/test_experiment.py)
