package cmd

import (
	"encoding/binary"
	"math"
	"math/bits"
)

// rmdupBloom probes one bit in each of count equally sized partitions.
type rmdupBloom struct {
	data  []byte
	count int // Number of partitions per index.
	width int // Bytes per partition.
}

// newRmdupBloom allocates exactly count * width bytes after CLI size validation.
func newRmdupBloom(count, width int) *rmdupBloom {
	return &rmdupBloom{data: make([]byte, count*width), count: count, width: width}
}

// probe derives a position from the key hash and partition number with the SplitMix64 mixer.
// Multiply-high maps the result to a partition of any size without division.
func (b *rmdupBloom) probe(hash uint64, partition int) (int, byte) {
	h := hash + uint64(partition+1)*0x9e3779b97f4a7c15
	h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9
	h = (h ^ (h >> 27)) * 0x94d049bb133111eb
	h ^= h >> 31
	position, _ := bits.Mul64(h, uint64(b.width)*8)
	return partition*b.width + int(position>>3), 1 << (position & 7)
}

// contains requires a hit in every partition for the same key.
func (b *rmdupBloom) contains(hash uint64) bool {
	for i := range b.count {
		index, mask := b.probe(hash, i)
		if b.data[index]&mask == 0 {
			return false
		}
	}
	return true
}

// add records a retained key in all partitions.
func (b *rmdupBloom) add(hash uint64) {
	for i := range b.count {
		index, mask := b.probe(hash, i)
		b.data[index] |= mask
	}
}

// projectedRate estimates the per-lookup false-positive probability after n distinct
// insertions under uniform hashing, using the actual partition width and count.
func (b *rmdupBloom) projectedRate(n uint64) float64 {
	fill := -math.Expm1(float64(n) * math.Log1p(-1/(8*float64(b.width))))
	return math.Pow(fill, float64(b.count))
}

// falsePositiveRate estimates the probability of an unseen key hitting every
// partition from the actual fraction of set bits in each partition.
func (b *rmdupBloom) falsePositiveRate() float64 {
	rate := 1.0
	for i := range b.count {
		var set uint64
		partition := b.data[i*b.width : (i+1)*b.width]
		for len(partition) >= 8 {
			set += uint64(bits.OnesCount64(binary.LittleEndian.Uint64(partition)))
			partition = partition[8:]
		}
		for _, block := range partition {
			set += uint64(bits.OnesCount8(block))
		}
		rate *= float64(set) / (8 * float64(b.width))
	}
	return rate
}
