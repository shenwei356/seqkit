"""Stream synthetic FASTA with the 25 record lengths of T2T-CHM13v2.0."""

import random
import sys


# Only lengths are taken from GCA_009914755.4. IDs and bases are synthetic.
LENGTHS = (
    248387328, 242696752, 201105948, 193574945, 182045439, 172126628,
    160567428, 146259331, 150617247, 134758134, 135127769, 133324548,
    113566686, 101161492, 99753195, 96330374, 84276897, 80542538,
    61707364, 66210255, 45090682, 51324926, 154259566, 62460029, 16569,
)


def generate(out, lengths=LENGTHS):
    """Write complete 60-base lines in bounded batches, except each final line."""
    rng = random.Random(42)
    dna = b"ACGT" * 64
    batch = 60 * 8192
    for i, length in enumerate(lengths, 1):
        out.write(b">r%02d\n" % i)
        for start in range(0, length, batch):
            bases = rng.randbytes(min(batch, length - start)).translate(dna)
            out.write(b"\n".join(bases[j:j + 60] for j in range(0, len(bases), 60)))
            out.write(b"\n")


if __name__ == "__main__":
    generate(sys.stdout.buffer)
