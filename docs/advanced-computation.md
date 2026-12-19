# Auditing free-energy networks in cycle coordinates

The [Go executable](../science/main.go) calculates a joint inconsistency statistic directly from measured differences, without fitting node potentials. This offers an independent check on the Python weighted fit and shows which observations make apparent cycle failures correlated.

```sh
go run ./science < examples/input.json
go test ./science
```

The input uses directed differences in the same order as the main study. The solver accepts disconnected components. It ignores the reference node because differencing around a closed path eliminates the energy origin.

## Constructing the contrasts

```mermaid
flowchart TD
    A[Read directed edge] --> B{Already connected?}
    B -->|No| C[Join trees in spanning forest]
    B -->|Yes| D[Close edge with signed tree path]
    D --> E[Record signed edge membership]
    E --> F[Accumulate shared covariance]
    F --> G[Triangular solve and joint statistic]
```

Edge indices are zero-based. Each cycle starts with a new non-tree edge in its stated direction, then follows the unique tree path back. A positive sign follows the recorded measurement and a negative sign reverses it. Every cycle contains one distinct non-tree edge, ensuring linear independence. A bridge belongs to no cycle. Such an observation is untestable using closure alone.

The signed contrast matrix C acts on measured differences y. For independent edge errors with known variances, form the closure vector d and covariance V.

$$
d=Cy,\qquad V=C\operatorname{diag}(s_e^2)C^T.
$$

A shared edge contributes a positive covariance when traversed in the same direction and a negative covariance otherwise. Marginal z-scores divide by the individual standard deviations. To combine them, factor V into a lower triangular matrix and its transpose, solve for whitened residuals, and sum their squares. No explicit inverse is formed.

## A case where counting cycles double-counts evidence

Three parallel measurements from A to B are 1, 2 and 3, each with standard deviation 1. Using the first edge as the tree gives closures 1 and 2. Both variances are 2 and covariance is 1. Squaring and summing the marginal z-scores gives 2.5. Accounting for covariance gives 2, the same residual statistic as fitting a common difference of 2.

In the included fixture the solver finds three degrees of freedom, a joint statistic of approximately 4.4746 and a bridge to E. The [tests](../science/main_test.go) compare with the stored Python fit, change the spanning-tree order, and exercise reversed orientations and disconnected components.

## Interpretation and computational limits

Under the independent Gaussian model with known edge variances, the joint statistic follows a chi-square distribution with one degree of freedom per independent cycle. Specific whitened coordinates depend on the ordering. The joint statistic is invariant under a valid basis change. A large value does not identify a faulty measurement.

The implementation stores a dense covariance and limits the basis to 500 cycles. A near-singular factorization fails explicitly. If inputs share simulation noise, the independent-edge covariance can misstate uncertainty even when the graph accounting is correct.
