import struct

# Load canonical GreedyMini order
with open("example_w16_k6_can.gm", "rb") as f:
    size = struct.unpack("<Q", f.read(8))[0]
    order = list(struct.unpack(f"<{size}Q", f.read(size * 8)))

k = (len(order) - 1).bit_length()
mask_k = (1 << k) - 1

with open("random_1m.seq", "rb") as f:
    seq = f.read()

odd_bits = 0
even_fwd = 0
even_rc = 0

# Prime first k - 1 bases
for base in seq[:k - 1]:
    bit1 = base & 1
    odd_bits = (odd_bits << 1) | (base >> 1)
    even_fwd = (even_fwd << 1) | bit1
    even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1))

# Stream remaining bases
for base in seq[k - 1:]:
    bit1 = base & 1
    odd_bits = ((odd_bits << 1) | (base >> 1)) & mask_k
    even_fwd = ((even_fwd << 1) | bit1) & mask_k
    even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1))

    rank = (order[odd_bits] << k) | min(even_fwd, even_rc)
    # Use this rank to calculate minimizers, build an index, etc.
