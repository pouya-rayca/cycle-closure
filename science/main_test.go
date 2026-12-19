package main

import (
	"encoding/json"
	"math"
	"os"
	"testing"
)

func TestTriangleWithBridge(t *testing.T) {
	r, err := analyze([]Edge{{"a", "b", 1, 1}, {"c", "b", -1, 1}, {"a", "c", 3, 1}, {"a", "d", 2, 3}})
	if err != nil || r.DF != 1 || math.Abs(r.ChiSquare-1./3) > 1e-12 || len(r.Bridges) != 1 || r.Bridges[0] != 3 {
		t.Fatal(r, err)
	}
}
func TestCorrelatedCycles(t *testing.T) {
	edges := []Edge{{"a", "b", 1, 1}, {"a", "b", 2, 1}, {"a", "b", 3, 1}}
	r, err := analyze(edges)
	if err != nil || r.Covariance[0][1] != 1 || math.Abs(r.ChiSquare-2) > 1e-12 {
		t.Fatal(r, err)
	}
	edges[0], edges[1] = edges[1], edges[0]
	s, _ := analyze(edges)
	if math.Abs(r.ChiSquare-s.ChiSquare) > 1e-12 {
		t.Fatal("basis choice changed joint statistic")
	}
}
func TestForest(t *testing.T) {
	r, err := analyze([]Edge{{"x", "y", 1, 1}, {"a", "b", 3, 1}})
	if err != nil || r.DF != 0 || r.Components != 2 || len(r.Bridges) != 2 {
		t.Fatal(r, err)
	}
}
func TestMalformedEdges(t *testing.T) {
	for _, s := range []string{`["a","b",null,1]`, `["a","b",1]`, `["a",3,1,1]`} {
		var e Edge
		if json.Unmarshal([]byte(s), &e) == nil {
			t.Fatal(s)
		}
	}
}
func TestAgreementWithWeightedFit(t *testing.T) {
	var in struct{ Edges []Edge }
	var out Report
	for path, v := range map[string]any{"../examples/input.json": &in, "../examples/report.json": &out} {
		b, err := os.ReadFile(path)
		if err != nil {
			t.Fatal(err)
		}
		if err = json.Unmarshal(b, v); err != nil {
			t.Fatal(err)
		}
	}
	r, err := analyze(in.Edges)
	if err != nil || math.Abs(out.ChiSquare-r.ChiSquare) > 1e-11 || r.DF != out.DF {
		t.Fatal(r, err)
	}
}
