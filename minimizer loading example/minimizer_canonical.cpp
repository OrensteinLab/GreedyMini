#include <fstream>
#include <vector>
#include <cstdint>
#include <algorithm>

int main() {
    // Load canonical GreedyMini order
    std::ifstream order_file("example_w16_k6_can.gm", std::ios::binary);
    uint64_t size = 0;
    order_file.read(reinterpret_cast<char*>(&size), sizeof(size));
    std::vector<uint64_t> order(size);
    order_file.read(reinterpret_cast<char*>(order.data()), size * sizeof(uint64_t));

    uint32_t k = 0;
    while ((1ULL << k) < size) k++;
    uint64_t mask_k = (1ULL << k) - 1;

    // Load pre-encoded sequence (0=A, 1=C, 2=G, 3=T)
    std::ifstream seq_file("random_1m.seq", std::ios::binary | std::ios::ate);
    std::streamsize seq_len = seq_file.tellg();
    seq_file.seekg(0, std::ios::beg);
    std::vector<uint8_t> seq(seq_len);
    seq_file.read(reinterpret_cast<char*>(seq.data()), seq_len);

    uint64_t odd_bits = 0, even_fwd = 0, even_rc = 0;

    // Prime first k - 1 bases
    for (size_t i = 0; i < k - 1; ++i) {
        uint64_t bit1 = seq[i] & 1;
        odd_bits = (odd_bits << 1) | (seq[i] >> 1);
        even_fwd = (even_fwd << 1) | bit1;
        even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1));
    }

    // Stream remaining bases
    for (size_t i = k - 1; i < seq.size(); ++i) {
        uint64_t bit1 = seq[i] & 1;
        odd_bits = ((odd_bits << 1) | (seq[i] >> 1)) & mask_k;
        even_fwd = ((even_fwd << 1) | bit1) & mask_k;
        even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1));

        uint64_t rank = (order[odd_bits] << k) | std::min(even_fwd, even_rc);
        // Use this rank to calculate minimizers, build an index, etc.
    }
    return 0;
}
