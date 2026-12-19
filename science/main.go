// Command science analyzes independent graph cycles in observation coordinates.
package main

import (
	"encoding/json"
	"fmt"
	"math"
	"os"
)

type Edge struct {
	From, To  string
	Delta, SE float64
}

func (e *Edge) UnmarshalJSON(b []byte) error {
	var parts []json.RawMessage
	if err := json.Unmarshal(b, &parts); err != nil || len(parts) != 4 {
		return fmt.Errorf("expected [source, destination, difference, standard error]")
	}
	for i, v := range []any{&e.From, &e.To, &e.Delta, &e.SE} {
		if string(parts[i]) == "null" || json.Unmarshal(parts[i], v) != nil {
			return fmt.Errorf("invalid edge field %d", i)
		}
	}
	return nil
}

type Term struct {
	Edge int `json:"edge"`
	Sign int `json:"sign"`
}

type Contrast struct {
	Terms      []Term  `json:"terms"`
	Closure    float64 `json:"closure"`
	MarginalZ  float64 `json:"marginal_z"`
	Innovation float64 `json:"whitened_z"`
}

type Report struct {
	Components int         `json:"components"`
	Contrasts  []Contrast  `json:"contrasts"`
	Bridges    []int       `json:"bridge_indices"`
	Covariance [][]float64 `json:"covariance"`
	DF         int         `json:"degrees_of_freedom"`
	ChiSquare  float64     `json:"chi_square"`
}

type arc struct {
	to   string
	step Term
}

// Build a spanning forest in observation order. Traversing the tree path
// opposite a new edge yields one independent contrast per non-tree edge.
func basis(edges []Edge) ([]Contrast, int, error) {
	forest := map[string][]arc{}
	parent := map[string]string{}
	root := func(v string) string {
		for parent[v] != v {
			parent[v] = parent[parent[v]]
			v = parent[v]
		}
		return v
	}
	components := 0
	contrasts := []Contrast{}
	for i, e := range edges {
		if e.From == "" || e.To == "" || e.From == e.To || e.SE <= 0 || math.IsNaN(e.SE) || math.IsInf(e.SE, 0) || math.IsNaN(e.Delta) || math.IsInf(e.Delta, 0) {
			return nil, 0, fmt.Errorf("invalid observation %d", i)
		}
		for _, v := range []string{e.From, e.To} {
			if _, exists := parent[v]; !exists {
				parent[v] = v
				components++
			}
		}
		u, v := root(e.From), root(e.To)
		if u != v {
			parent[u] = v
			components--
			forest[e.From] = append(forest[e.From], arc{e.To, Term{i, 1}})
			forest[e.To] = append(forest[e.To], arc{e.From, Term{i, -1}})
			continue
		}
		if len(contrasts) >= 500 {
			return nil, 0, fmt.Errorf("dense covariance limited to 500 cycles")
		}
		terms := []Term{{i, 1}}
		terms = append(terms, treePath(forest, e.To, e.From)...)
		contrasts = append(contrasts, Contrast{Terms: terms})
	}
	return contrasts, components, nil
}

func treePath(forest map[string][]arc, src, dst string) []Term {
	queue := []string{src}
	previous := map[string]arc{src: {}}
	for len(queue) > 0 {
		v := queue[0]
		queue = queue[1:]
		if v == dst {
			break
		}
		for _, edge := range forest[v] {
			if _, seen := previous[edge.to]; seen {
				continue
			}
			previous[edge.to] = arc{v, edge.step}
			queue = append(queue, edge.to)
		}
	}
	terms := []Term{}
	for v := dst; v != src; v = previous[v].to {
		terms = append(terms, previous[v].step)
	}
	for i, j := 0, len(terms)-1; i < j; i, j = i+1, j-1 {
		terms[i], terms[j] = terms[j], terms[i]
	}
	return terms
}

// Whiten with a lower triangular solve, preserving the original covariance.
func whiten(cov [][]float64, contrasts []Contrast) (float64, error) {
	lower := make([][]float64, len(cov))
	total := 0.
	for i, row := range cov {
		lower[i] = make([]float64, i+1)
		residual := contrasts[i].Closure
		for j := 0; j <= i; j++ {
			value := row[j]
			for k := 0; k < j; k++ {
				value -= lower[i][k] * lower[j][k]
			}
			if i == j {
				if !(value > 0) || math.IsInf(value, 0) {
					return 0, fmt.Errorf("unstable covariance at cycle %d", i)
				}
				lower[i][i] = math.Sqrt(value)
			} else {
				lower[i][j] = value / lower[j][j]
				residual -= lower[i][j] * contrasts[j].Innovation
			}
		}
		contrasts[i].MarginalZ = contrasts[i].Closure / math.Sqrt(row[i])
		z := residual / lower[i][i]
		contrasts[i].Innovation = z
		total += z * z
	}
	return total, nil
}

func analyze(edges []Edge) (Report, error) {
	if len(edges) == 0 {
		return Report{}, fmt.Errorf("no observations")
	}
	contrasts, components, err := basis(edges)
	if err != nil {
		return Report{}, err
	}
	r := Report{Components: components, Contrasts: contrasts, DF: len(contrasts), Bridges: []int{}, Covariance: make([][]float64, len(contrasts))}
	// Inverted index of signed cycle membership for each measured edge.
	memberships := make([][]struct{ cycle, sign int }, len(edges))
	for i, c := range contrasts {
		r.Covariance[i] = make([]float64, len(contrasts))
		for _, t := range c.Terms {
			contrasts[i].Closure += float64(t.Sign) * edges[t.Edge].Delta
			memberships[t.Edge] = append(memberships[t.Edge], struct{ cycle, sign int }{i, t.Sign})
		}
	}
	for k, uses := range memberships {
		if len(uses) == 0 {
			r.Bridges = append(r.Bridges, k)
			continue
		}
		v := edges[k].SE * edges[k].SE
		for _, a := range uses {
			for _, b := range uses {
				r.Covariance[a.cycle][b.cycle] += v * float64(a.sign*b.sign)
			}
		}
	}
	r.ChiSquare, err = whiten(r.Covariance, contrasts)
	return r, err
}

func run() error {
	var d struct {
		Edges []Edge `json:"edges"`
	}
	if err := json.NewDecoder(os.Stdin).Decode(&d); err != nil {
		return err
	}
	report, err := analyze(d.Edges)
	if err != nil {
		return err
	}
	enc := json.NewEncoder(os.Stdout)
	enc.SetIndent("", "  ")
	return enc.Encode(report)
}
func main() {
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}
