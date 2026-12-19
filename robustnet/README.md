# Can a robust fit identify which transformation failed?

Suppose a network has two independent routes to a molecule and their free-energy differences disagree. A heavy-tailed likelihood lets the fit place much of that discrepancy on one transformation. Which one? In this experiment, two explanations give exactly the same likelihood and very different errors.

[Estimator and sensitivity](inference.py) · [Paired experiment](study.py) · [Recorded results](results.json) · [Analytical checks](tests/test_robustnet.py)

## Reproduce the analysis

From the repository root, install the test extra and run the two commands below. The simulation requires only NumPy. The first command uses the [existing example](../examples/input.json). Each row gives the source, destination, observed destination minus source, and positive error scale in a common energy unit.

```sh
python -m pip install -e '.[test]'
python -m robustnet fit examples/input.json --df 4
python -m robustnet study --df 4 --shift 10 --seed 827 --repeats 120
python -m pytest -q robustnet/tests
```

On the example, the D estimate relative to A moves from 0.5604 under ordinary weighted fitting to 0.4976 under the Student model. Both fits preserve the D to E contrast of 1.2 exactly. Removing that observation isolates E. An error in the contrast propagates to E without any inconsistency elsewhere.

## A matched test of three edge locations

```mermaid
graph LR
    A --- B
    A --- C
    A --- D
    B --- C
    B --- D
    C --- D
    A --- E
    D --- E
    D --- F
    F --- G
```

A through D form a complete graph. E has two neighbors. F and G hang from D by a single bridge. In each repetition, all four conditions share the same ten independent Gaussian errors with standard deviation 0.15 kcal/mol. The three contamination conditions add the same randomly signed 1.5 kcal/mol error to a different edge. All fitted scales stay fixed at 0.15.

For each fit we calculate RMSE over the 21 unordered node differences, including pairs without a direct edge. Each row averages 120 such scores. The last column gives the Monte Carlo standard error of the paired difference across repetitions. Every number after the leverage column has units of kcal/mol.

| Shifted edge | Gaussian leverage | Weighted least squares | Student with 4 df | Student minus ordinary | MC standard error |
|---|---:|---:|---:|---:|---:|
| None | — | 0.1544 | 0.1548 | +0.0004 | 0.0007 |
| AB | 0.475 | 0.3542 | 0.1682 | −0.1861 | 0.0048 |
| AE | 0.600 | 0.4189 | 0.4631 | +0.0442 | 0.0043 |
| DF | 1.000 | 1.0491 | 1.0500 | +0.0009 | 0.0007 |

**AB** has enough alternate paths for the robust fit to discount its observation. Its mean weight relative to a zero-residual observation fell to 0.047.

**AE** produced equal-loss solutions in every repetition. Reflecting E around the midpoint of the two implied E values exchanges the residual magnitudes on AE and DE. Equal scales make their combined loss invariant. The mean best-case RMSE across tied solutions was 0.173 and the mean worst case was 0.753. Choosing between them using simulated truth would leak the evaluation target into estimation. The table instead averages the two scores within each repetition, equivalent to picking a tied solution uniformly at random in expectation. Averaging the potentials would define a different estimator.

**DF** retained full weight. The extra error moved F and G together, preserving their mutual contrast and changing every contrast that crossed the cut. For this failure, another independent route into the F–G subgraph would supply information the robust loss cannot recover.

## Estimation and local sensitivity

Let X be the signed incidence matrix with the anchor column removed. For observation y and scale s, define the residual and loss by

$$
r_i = (y_i-X_i g)/s_i,
\qquad
L(g) = \frac{\nu+1}{2}\sum_i\log(1+r_i^2/\nu).
$$

The scale parameter is the supplied Gaussian standard error used as a Student scale. At four degrees of freedom the implied Student variance is twice its squared scale. This comparison fixes a working residual scale across methods.

The solver starts from the weighted least-squares solution and each connected leave-one-edge-out solution. Each start uses **all** observations during iteration, with weights proportional to $(\nu+1)/(\nu+r_i^2)$. It stops when the maximum change in a scaled fitted edge is at most $10^{-9}$. The final curvature check matters because the weighted updates can stop at a saddle.

For $A=\mathrm{diag}(1/s)X$, the diagonal matrix D has entries $(\nu+1)(\nu-r_i^2)/(\nu+r_i^2)^2$. Differentiating the stationarity condition gives

$$
\frac{\partial g}{\partial y}
= (A^T D A)^{-1} A^T D \,\mathrm{diag}(1/s).
$$

The implementation factors A by QR and uses linear solves. It checks curvature in orthonormal coordinates, retaining solutions whose smallest eigenvalue exceeds $10^{-10}$. Predictions closer than $10^{-7}$ in maximum scaled edge difference count as the same solution. The study treats loss gaps up to $10^{-8}$ as ties.

### Reading a fit report

- Inspect `tied_minima`, `modes` and `unresolved_starts` first. The search can miss local minima. A rejected start may have reached a saddle, failed the rank or curvature check, or exhausted the 500-step limit. In the AE condition, 100 of 120 runs rejected at least one start. All retained two or more tied minima.
- Each mode lists its own relative weights in input order. Edge-level sensitivity diagnostics refer to the first returned mode. Ordering within a tie can depend on floating-point arithmetic.
- `potential_response` gives the local derivative of each anchored potential with respect to the observed edge. The destination response minus the source response gives `local_student_leverage`. Negative curvature contributions from large residuals allow this derivative to fall outside the usual interval from zero to one. The derivative cannot predict jumps between modes.
- `bridge` uses graph reachability after deleting the individual observation. Parallel edges remain distinct. A tiny residual on a bridge carries no evidence of accuracy.

The [tests](tests/test_robustnet.py) check the closed-form roots for two opposing measurements, the weighted projection of a triangle closure, central differences of every response column, and invariance to reference, orientation and units. The simulator isolates single faults on one synthetic topology. Shared simulation biases, correlated uncertainties and simultaneous failures require separate analysis. A low weight alone is insufficient grounds to discard a measurement.
