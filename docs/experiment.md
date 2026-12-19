# Experimental protocol

**Check uncertainty calibration under correlated edge errors**

In a four-node network, simulate noise from independent edge measurements and shared node offsets. The latter cancel around every cycle. Compare nominal 95% coverage from diagonal weighting with generalized least squares after Cholesky whitening. The simulated covariance is known by construction.

## Reproduction

```sh
python -m cycleclosure.experiment > reproduced.json
python -m pytest -q tests/test_experiment.py tests/test_audit.py
```

Run these commands from the repository root. The study constructs its own cases in [experiment.py](../cycleclosure/experiment.py). Editing the CLI example changes a separate run. Keep both inputs when reporting a discrepancy.

## Recorded observation

With known correlated errors, 95% interval coverage ranged from 93.9% to 95.6% across the three estimated nodes. Diagonal weighting gave 88.2% to 89.5%.

[Inspect the recorded values](../examples/experiment.json). The numbers describe one scripted experiment. Signal strength, sampling scheme and input distribution constrain any extrapolation.

## A falsification exercise

Reverse the direction of an edge and negate its measurement. Potential differences and chi-square should be invariant. The corresponding residual must reverse sign.

Keep the original file unchanged and write the altered data to `alternative.json`. Run the following comparison before inspecting any aggregate metric.

```sh
cycle-closure examples/input.json > baseline.json
cycle-closure alternative.json > alternative-report.json
diff -u baseline.json alternative-report.json
```

A nonzero diff exit status is expected when the output changes. Check which fields moved, whether the change propagated to the audit and whether it is consistent with the mechanism above.

## What to record in a replication

Include the exact Git revision, input, Python version, dependencies, random seed where applicable and both reports. Describe any excluded cases, changed denominators or unavailable metrics. Record a null result as carefully as a positive one.

Begin with bridge status. A bridge can have a tiny fitted residual simply because there is no competing constraint. Next examine the signed leave-one-out score. Its denominator includes uncertainty in the alternate route, which grows as information is removed.
