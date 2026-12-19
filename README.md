# Reconciling relative free energies when transformations disagree

**The smallest absolute residual in this example belongs to the one transformation that has no independent check.** Changing that measurement by half an energy unit moves the inferred free energy of E by exactly the same amount. The network’s joint consistency statistic stays at 4.4746.

This repository is a worked investigation of what a network of relative measurements can establish. You can fit anchored node potentials, reconstruct the same goodness-of-fit statistic entirely from cycles, remove individual measurements to test their support and compare Gaussian and heavy-tailed error models under planted failures.

[Reproduce the fit](#run-the-study) · [Change a measurement](RESEARCH.md) · [Audit cycles](docs/advanced-computation.md) · [Study ambiguous failures](robustnet/README.md) · [Verification](docs/verification.md)

![Two redundant paths constrain a network, while the sole connection to E transmits an error without increasing the residual.](figures/network-cut.svg)

## Read the graph before the numbers

The seven directed measurements below come from [a synthetic five-node network](examples/input.json). Each arrow points from source to destination. Its label is the observed destination potential minus the source potential. All observations and standard errors must use the same energy unit.

```mermaid
graph TD
    A["A · reference"] -->|1.00| B["B"]
    B -->|0.40| C["C"]
    A -->|1.45| C
    C -->|−1.00| D["D"]
    B -->|−0.65| D
    D -->|−0.90| A
    D -->|1.20| E["E"]
```

Start at A and follow A → B → C. The sum is 1.40. The direct A → C measurement is 1.45. Using the direct observation minus the indirect route gives a closure of +0.05. Reversing the traversal changes the sign but preserves the magnitude.

The standard errors on the three edges are 0.10, 0.15 and 0.12. Assuming independent errors, the variance of that closure is 0.0100 + 0.0225 + 0.0144 = 0.0469. The corresponding standardized discrepancy is 0.05 divided by the square root of 0.0469, or **0.231**. This is the first marginal score in the [cycle report](science/result.json).

The D → E arrow has a different role. Remove it and E becomes isolated. No signed sum around a loop can contain this edge exactly once. This topological fact holds regardless of how precisely the measurement was made.

## Run the study

In a checkout of this repository, use Python 3.11 or 3.12. The second analysis below simulates a separate four-node network with correlated measurement errors.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test,service]'
cycle-closure examples/input.json > fit.json
python -m cycleclosure.experiment > correlation.json
python -m pytest -q
```

Compare your files with the [reference fit](examples/report.json) and [coverage study](examples/experiment.json). Retain edge order when comparing residuals. Every audit index is zero-based. The first element of each input edge is its source, followed by destination, measured difference and positive standard error. Supplying a variance in the last field would square the intended uncertainty again inside the fit.

### Setting the reference

All observations remain unchanged if a constant is added to every node. The solver fixes A to zero and estimates B, C, D and E. Its zero standard error for A follows by definition. It gives no information about the absolute free energy of A.

| Node relative to A | Estimate | Standard error |
|---|---:|---:|
| B | 1.0673 | 0.0833 |
| C | 1.4754 | 0.0939 |
| D | 0.5604 | 0.1161 |
| E | 1.7604 | 0.1532 |

The [design matrix](cycleclosure/model.py) gives each edge a row with −1 at its source and +1 at its destination, omitting the reference column. After dividing each row and observation by the supplied standard error, a singular value decomposition solves the weighted problem and supplies the covariance. The rank check rejects a disconnected or numerically singular design.

### Recovering a contrast and its uncertainty

Suppose the quantity of interest is E relative to D. Their reported values differ by 1.2. Their errors share the entire uncertainty in reaching D from A, so adding the two node variances overstates the contrast variance. Use the off-diagonal entry.

$$
\mathrm{Var}(\hat g_E-\hat g_D)=C_{EE}+C_{DD}-2C_{DE}.
$$

With the recorded covariance this gives 0.0234775 + 0.0134775 − 2 × 0.0134775 = 0.0100. Its square root is 0.10, precisely the uncertainty supplied on the bridge.

```sh
python - <<'PY'
import json
from math import sqrt
from pathlib import Path

fit = json.loads(Path("fit.json").read_text())
order = fit["covariance_order"]
i, j = order.index("E"), order.index("D")
c = fit["covariance"]
variance = c[i][i] + c[j][j] - 2 * c[i][j]
print(fit["nodes"]["E"]["value"] - fit["nodes"]["D"]["value"])
print(sqrt(variance))
PY
```

Use `covariance_order` to locate rows and columns. The anchor is absent from that list. When one endpoint is the anchor, the other node’s reported standard error already describes the contrast.

## Why can a wrong free energy give a perfect residual?

The [deletion audit](cycleclosure/audit.py) temporarily removes each edge and asks whether the remaining observations can predict it. Where another path survives, the audit combines the uncertainty of the omitted measurement with the prediction variance from the reduced fit.

```mermaid
flowchart TD
    A["Remove one observation"] --> B{"Still connected?"}
    B -->|No| C["Report bridge status"]
    B -->|Yes| D["Refit remaining network"]
    D --> E["Predict omitted difference"]
    E --> F["Add measurement and prediction variances"]
    F --> G["Standardize discrepancy"]
    C --> H["Seek another independent path"]
```

For D → A, edge 4, the remaining network predicts about −0.388. The measurement is −0.90. Their combined standard error is 0.246 and the standardized discrepancy is −2.085. It is a useful prompt to inspect all routes constraining that contrast. Several measurements could contribute to the mismatch.

Edge 6 instead receives `bridge` status. The [perturbation study](RESEARCH.md) demonstrates why. Adding 0.5 to this edge moves E from 1.7604 to 2.2604, preserving every residual. Adding the same amount to A → C increases the joint statistic from 4.4746 to 9.4460. Only the latter perturbation faces an independent route.

## Auditing free-energy networks in cycle coordinates

The [Go implementation](science/main.go) operates directly on measured differences. Use Go 1.22 or later to check the reference result independently of the fitted potentials.

```sh
go run ./science < examples/input.json
go test ./science
```

A spanning tree on five connected nodes contains four edges. Each of the remaining three edges closes a distinct fundamental cycle. These form a linearly independent set of contrasts, but their random errors can be correlated through shared edges.

```mermaid
flowchart TD
    M["Seven measurements"] --> W["Whiten edge equations"]
    W --> P["Fit four free potentials"]
    P --> R["Squared residual norm"]
    M --> T["Build a spanning tree"]
    T --> C["Three signed closures"]
    C --> V["Whiten cycle covariance"]
    V --> S["Squared closure norm"]
    R --> J["Compare joint statistics"]
    S --> J
```

The first two closures in the example have covariance −0.0325 because shared errors enter with opposite signs. The cycle solver accounts for those cross terms with a triangular solve. Both computational paths give 4.474592 on three degrees of freedom. Changing the tree can change the individual contrasts. The [Go tests](science/main_test.go) check that the combined statistic survives a change of basis.

The cycle solver accepts separate components because each can have internal loops. The anchored fit requires a connected graph to compare all nodes. The [cycle derivation](docs/advanced-computation.md) also explains the dense covariance limit of 500 independent cycles.

<a id="what-to-look-for"></a>

## What to look for when errors share a source

Shared simulation noise can survive even perfect cycle closure. If every edge incident to a node inherits a consistent shift in that node’s potential, the shifts cancel around every loop. The fitted node can still be wrong.

In the [correlated-error experiment](cycleclosure/experiment.py), 2,000 replicates include independent edge noise and a shared node contribution. Using the known covariance gives empirical coverage from 93.85% to 95.55% across three nominal 95% intervals. Keeping only the diagonal gives 88.15% to 89.50%. The ordinary command assumes independent edge errors. The experiment demonstrates the consequences of relaxing that assumption in a controlled setting.

## When does a robust loss still pick the wrong edge?

```sh
python -m robustnet fit examples/input.json --df 4
python -m robustnet study --df 4 --shift 10 --seed 827 --repeats 120
python -m pytest -q robustnet/tests
```

The [robustness study](robustnet/README.md) uses a [separate estimator and simulator](robustnet/). It plants a signed 1.5 kcal/mol error at different locations in a **separate seven-node graph**. It compares all 21 unordered node differences against known truth. Each value below averages the per-run root mean squared error over 120 repetitions.

| Location | Weighted fit | Student fit, 4 df |
|---|---:|---:|
| No planted error | 0.1544 | 0.1548 |
| AB inside a dense subgraph | 0.3542 | 0.1682 |
| AE with two competing routes | 0.4189 | 0.4631 |
| DF on a bridge | 1.0491 | 1.0500 |

At AE the robust objective admits equally good explanations. The [recorded results](robustnet/results.json) average tied solutions’ errors within each repetition. Choosing whichever fit happens to agree with the simulated truth would contaminate evaluation. Check the returned modes and unresolved starts before interpreting a low relative weight as evidence against an observation.

## A two-minute check on a proposed data import

Before running a new graph, reverse one transformation in a copy of the input. Exchange its source and destination and negate the observed difference. Keep the standard error positive. Its residual should change sign. The node potentials and joint statistic should stay fixed. A change in the fit often exposes a sign convention error in an upstream exporter.

```sh
python - <<'PY'
import json
from pathlib import Path
import numpy as np
from cycleclosure.model import analyze

data = json.loads(Path("examples/input.json").read_text())
original = analyze(data)
a, b, delta, se = data["edges"][2]
data["edges"][2] = [b, a, -delta, se]
flipped = analyze(data)
np.testing.assert_allclose(original["chi_square"], flipped["chi_square"])
for key, node in original["nodes"].items():
    np.testing.assert_allclose(node["value"], flipped["nodes"][key]["value"])
np.testing.assert_allclose(original["residual"][2], -flipped["residual"][2])
print("Orientation check passed")
PY
```

An independent second measurement in the reverse direction can be informative. A reverse row mechanically generated from an existing observation contributes no new evidence. If both are passed to an independent-error model, the pair receives double weight and the reported standard errors can shrink artificially. Keep a measurement identifier separate from the directed endpoint pair so the importer can distinguish these cases.

## Read the implementation

Start with the [methods](docs/methods.md) and [experiment protocol](docs/experiment.md). The [Python tests](tests) cover the primary fit. The [Rust verifier](native/check.rs) reconstructs signed residuals conditional on fitted node values. Follow the [verification instructions](docs/verification.md) for the Java comparison step.

For repeated studies, keep source identifiers and edge orientations with each run. The [service guide](docs/operations.md) covers retries and the [storage model](docs/architecture.md) describes metric history. A disconnected fit calls for separate component analyses or an additional measurement. Assigning an arbitrarily tiny uncertainty to a guessed connecting edge would manufacture precision.

## Scope and provenance

All supplied measurements and failure scenarios are synthetic. This research software includes AI-assisted implementation and documentation. Related projects share the local service, Go batch client and Java comparison utilities. Independent numerical agreement checks calculations under stated assumptions. External measurements are needed to identify biases that preserve network consistency.
