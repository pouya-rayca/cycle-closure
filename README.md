# Reconciling relative free energies across a network of transformations

[![Tracked source bytes by language, including tests](docs/source-bytes.svg)](#implementation-map)

If three reported transformations form a loop, their signed sum ought to vanish. A residual tells us something is inconsistent. Localizing the cause requires another independent path through the graph.

Reconcile noisy molecular free-energy differences with weighted graph inference and independent cycle checks. The package runs as a Python command or as a local experiment service. The included study uses synthetic examples.

```mermaid
flowchart LR
    A["Directed observations"]
    B["Anchor and whiten"]
    C["Fit node potentials"]
    D["Remove one edge"]
    E["Compare alternate paths"]
    A --> B --> C --> D --> E
```

## Additional analysis

**[Auditing free-energy networks in cycle coordinates](docs/advanced-computation.md)**

The [Go executable](science/main.go) calculates a joint inconsistency statistic directly from measured differences, without fitting node potentials. This offers an independent check on the Python weighted fit and shows which observations make apparent cycle failures correlated.

```sh
go run ./science < examples/input.json
```

[Go implementation](science/main.go) · [Test cases](science/main_test.go) · [Example result](science/result.json)

## Implementation map

The chart counts bytes in tracked source and test files by extension. It excludes data, documentation, lockfiles and workflow configuration. Rebuild it from the repository root with `python scripts/source_bytes.py` after staging new files. GitHub Linguist uses its own classification rules.

| Language | Module | Responsibility |
| --- | --- | --- |
| Python | [Model](cycleclosure/model.py) · [FastAPI](cycleclosure/service.py) | Research computation and experiment API |
| Go | [Batch client](cmd/batch/batch.go) | Concurrent submissions with ordered receipts |
| Rust | [Independent calculation](native/check.rs) | Recompute selected measurements from tabular observations |
| Java | [Comparison utility](native/Compare.java) | Validate keys and numerical tolerances |
| SQL | [SQLite schema](cycleclosure/schema.sql) | Transactional storage and windowed comparisons |
| Shell | [Verification script](scripts/check.sh) | Build and run the cross-language checks |

## Run the study

Use Python 3.11 or 3.12 from the repository root.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[test,service]'
cycle-closure examples/input.json
python -m cycleclosure.experiment
python -m pytest -q
```

The first command after installation reads [this input](examples/input.json) and writes a JSON report to standard output. The second runs the [controlled study](cycleclosure/experiment.py). Compare your output with the [reference report](examples/report.json) and [recorded experiment](examples/experiment.json). Minor floating-point differences can occur across numerical libraries.

## What to look for

With known correlated errors, 95% interval coverage ranged from 93.9% to 95.6% across the three estimated nodes. Diagonal weighting gave 88.2% to 89.5%.

Begin with bridge status. A bridge can have a tiny fitted residual simply because there is no competing constraint. Next examine the signed leave-one-out score. Its denominator includes uncertainty in the alternate route, which grows as information is removed.

## Read the implementation

| Question | Start here |
| --- | --- |
| Which assumptions drive the result? | [Derivation, worked example and failure modes](docs/methods.md) |
| What does the estimator actually compute? | [Core implementation](cycleclosure/model.py) and [audit](cycleclosure/audit.py) |
| Which checks are independent? | [Verification protocol](docs/verification.md) and [Rust computation](native/check.rs) |
| How are runs stored and compared? | [Architecture and transaction model](docs/architecture.md) |
| How do I replay a batch? | [Operator guide](docs/operations.md) |
| How do I challenge the assumptions? | [Tests](tests) and [experiment design](docs/experiment.md) |

## Scope and provenance

Edge errors often share simulation inputs. Ignoring such correlations can distort uncertainty. A tree has zero closure degrees of freedom even if its measurements are poor. The example uses synthetic data. Its results are a check on the implementation and carry no empirical performance claim.

This research prototype includes AI-assisted code and documentation. The model, audit, experiment and Rust calculation are specific to this project. The local run service, Go client and Java comparison utility follow a shared implementation across the portfolio so each repository can run independently.
