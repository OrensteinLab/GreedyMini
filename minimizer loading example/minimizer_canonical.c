#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

int main(void) {
    // Load canonical GreedyMini order
    FILE* order_file = fopen("example_w16_k6_can.gm", "rb");
    uint64_t size = 0;
    fread(&size, sizeof(uint64_t), 1, order_file);
    uint64_t* order = (uint64_t*)malloc(size * sizeof(uint64_t));
    fread(order, sizeof(uint64_t), size, order_file);
    fclose(order_file);

    uint32_t k = 0;
    while ((1ULL << k) < size) k++;
    uint64_t mask_k = (1ULL << k) - 1;

    // Load pre-encoded sequence (0=A, 1=C, 2=G, 3=T)
    FILE* seq_file = fopen("random_1m.seq", "rb");
    fseek(seq_file, 0, SEEK_END);
    long seq_len = ftell(seq_file);
    fseek(seq_file, 0, SEEK_SET);
    uint8_t* seq = (uint8_t*)malloc(seq_len);
    fread(seq, 1, seq_len, seq_file);
    fclose(seq_file);

    uint64_t odd_bits = 0, even_fwd = 0, even_rc = 0;

    // Prime first k - 1 bases
    for (size_t i = 0; i < k - 1; ++i) {
        uint64_t bit1 = seq[i] & 1;
        odd_bits = (odd_bits << 1) | (seq[i] >> 1);
        even_fwd = (even_fwd << 1) | bit1;
        even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1));
    }

    // Stream remaining bases
    for (size_t i = k - 1; i < (size_t)seq_len; ++i) {
        uint64_t bit1 = seq[i] & 1;
        odd_bits = ((odd_bits << 1) | (seq[i] >> 1)) & mask_k;
        even_fwd = ((even_fwd << 1) | bit1) & mask_k;
        even_rc = (even_rc >> 1) | ((1 - bit1) << (k - 1));

        uint64_t min_even = (even_fwd < even_rc) ? even_fwd : even_rc;
        uint64_t rank = (order[odd_bits] << k) | min_even;
        // Use this rank to calculate minimizers, build an index, etc.
    }

    free(seq);
    free(order);
    return 0;
}
