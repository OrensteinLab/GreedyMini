import struct

# Load standard GreedyMini order
with open("example_order_w10_k11.gm", "rb") as f:
    size = struct.unpack("<Q", f.read(8))[0]
    order = list(struct.unpack(f"<{size}Q", f.read(size * 8)))

k = (len(order) - 1).bit_length()
mask_k = (1 << k) - 1

with open("random_1m.seq", "rb") as f:
    seq = f.read()

odd_bits = 0
even_bits = 0

# Prime first k - 1 bases
for base in seq[:k - 1]:
    odd_bits = (odd_bits << 1) | (base >> 1)
    even_bits = (even_bits << 1) | (base & 1)

# Stream remaining bases
for base in seq[k - 1:]:
    odd_bits = ((odd_bits << 1) | (base >> 1)) & mask_k
    even_bits = ((even_bits << 1) | (base & 1)) & mask_k

    rank = (order[odd_bits] << k) | even_bits
    # Use this rank to calculate minimizers, build an index, etc.
