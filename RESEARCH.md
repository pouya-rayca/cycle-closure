# Why can a wrong free energy give a perfect residual?

[Project overview](README.md) · [Baseline report](examples/report.json) · [Method notes](docs/methods.md) · [Model tests](tests/test_model.py)

## Redundancy is a property of the graph

The [example](examples/input.json) has five nodes and seven measured differences. Fixing A gives four unknown potentials and three independent residual directions. Only one transformation touches E.

```mermaid
graph LR
    A --> B
    B --> C
    A -->|edge 2| C
    C --> D
    D --> A
    B --> D
    D -->|edge 6| E
```

Add 0.5 to a single directed measurement, keeping every stated standard error fixed. Edge numbers use zero-based input order. Each fit starts from the original observations.

| Measurement changed | χ² | D relative to A | E relative to A | Residual on D → E |
|---|---:|---:|---:|---:|
| None | 4.4746 | 0.5604 | 1.7604 | ≈ 0 |
| D → E | 4.4746 | 0.5604 | 2.2604 | ≈ 0 |
| A → C | 9.4460 | 0.6896 | 1.8896 | ≈ 0 |

An arbitrary shift of E absorbs the entire D → E perturbation. For A → C, the other routes constrain both endpoints. Least squares spreads the mismatch across the network.

## Reproduce the comparison

After [installing the project](README.md#run-the-study), run this block from the repository root. It works on copies of the synthetic fixture and leaves the original files unchanged.

```sh
python - <<'PYTHON'
import json
from copy import deepcopy
from pathlib import Path
from cycleclosure.model import analyze

data = json.loads(Path("examples/input.json").read_text())
for edge in (None, 6, 2):
    d = deepcopy(data)
    if edge is not None:
        d["edges"][edge][2] += 0.5
    result = analyze(d)
    print(edge, result["chi_square"], result["nodes"]["D"]["value"],
          result["nodes"]["E"]["value"], result["residual"][6])
PYTHON
```

## What to inspect after fitting

Read the deletion status in the [edge audit](examples/report.json) first. Removing D → E disconnects E. The data cannot supply a competing estimate for that edge. A low reported edge uncertainty can still propagate into a precise but systematically shifted estimate for E.

Next inspect the [cycle calculation](docs/advanced-computation.md). Multiple cycles that share one edge also share its error. Counting each loop as an independent alarm overstates evidence. The joint statistic accounts for this covariance under the assumed measurement model.

For an additional check, change the anchor and compare E minus D. The fitted node values will move together, while the contrast should stay at the measured difference. To challenge that difference empirically, add an independently measured path to E.

## Trace the calculation

[Model](cycleclosure/model.py) · [Audit](cycleclosure/audit.py) · [Audit tests](tests/test_audit.py) · [Controlled experiment](cycleclosure/experiment.py)

## Related experiment

[Heavy-tailed inference and ambiguous network cuts](robustnet/README.md)

In [paired simulations](robustnet/results.json), Student-t fitting reduced contrast error when the network supplied redundant paths. Two edges linking otherwise separate groups could produce equally plausible solutions with different free energies. The study retains those competing fits.
