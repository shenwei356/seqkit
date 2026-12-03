package cmd

import (
	"math"
	"testing"
)

// TestRmdupBloomRequiresAllPartitions checks that a miss anywhere is decisive.
func TestRmdupBloomRequiresAllPartitions(t *testing.T) {
	const hash uint64 = 625
	for _, count := range []int{1, 3, 4, 8} {
		const width = 257 // Includes a trailing byte after the full words.
		b := newRmdupBloom(count, width)
		if b.contains(hash) || b.falsePositiveRate() != 0 {
			t.Fatal("empty filter reports a hit")
		}
		b.add(hash)
		if !b.contains(hash) {
			t.Fatal("inserted key was missed")
		}
		want := math.Pow(1.0/(width*8), float64(count))
		if got := b.falsePositiveRate(); math.Abs(got-want) > want*1e-12 {
			t.Errorf("%d partitions: observed rate %g, want %g", count, got, want)
		}
		if got := b.projectedRate(1); math.Abs(got-want) > want*1e-12 {
			t.Errorf("%d partitions: projected rate %g, want %g", count, got, want)
		}
		for i := range count {
			at, mask := b.probe(hash, i)
			if at/width != i {
				t.Fatalf("probe %d outside its partition", i)
			}
			b.data[at] &^= mask
			if b.contains(hash) {
				t.Fatalf("hit with partition %d missing", i)
			}
			b.add(hash)
		}
		for i := range b.data {
			b.data[i] = 0xff
		}
		if !b.contains(hash+1) || b.falsePositiveRate() != 1 {
			t.Fatal("saturated filter must report every key present")
		}
	}
}
