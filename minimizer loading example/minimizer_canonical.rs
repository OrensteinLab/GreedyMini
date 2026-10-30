use std::fs;
use std::io;

fn main() -> io::Result<()> {
    // Load canonical GreedyMini order
    let order_bytes = fs::read("example_w16_k6_can.gm")?;
    let size = u64::from_le_bytes(order_bytes[..8].try_into().unwrap()) as usize;
    let order: Vec<u64> = order_bytes[8..]
        .chunks_exact(8)
        .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
        .collect();

    let mut k = 0u32;
    while (1usize << k) < size { k += 1; }
    let mask_k = (1u64 << k) - 1;

    // Load pre-encoded sequence (0=A, 1=C, 2=G, 3=T)
    let seq = fs::read("random_1m.seq")?;

    let mut odd_bits = 0u64;
    let mut even_fwd = 0u64;
    let mut even_rc = 0u64;

    // Prime first k - 1 bases
    for &base in &seq[..(k as usize - 1)] {
        let bit1 = (base & 1) as u64;
        odd_bits = (odd_bits << 1) | ((base >> 1) as u64);
        even_fwd = (even_fwd << 1) | bit1;
        even_rc = (even_rc >> 1) | (((1 - bit1) as u64) << (k - 1));
    }

    // Stream remaining bases
    for &base in &seq[(k as usize - 1)..] {
        let bit1 = (base & 1) as u64;
        odd_bits = ((odd_bits << 1) | ((base >> 1) as u64)) & mask_k;
        even_fwd = ((even_fwd << 1) | bit1) & mask_k;
        even_rc = (even_rc >> 1) | (((1 - bit1) as u64) << (k - 1));

        let rank = (order[odd_bits as usize] << k) | even_fwd.min(even_rc);
        // Use this rank to calculate minimizers, build an index, etc.
    }

    Ok(())
}
