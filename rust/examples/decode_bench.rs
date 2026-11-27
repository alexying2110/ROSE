//! Times the BAM reader: `cargo run --release --example decode_bench -- <bam> [threads]`
use std::time::Instant;
fn main() {
    let path = std::env::args().nth(1).expect("bam path");
    let threads: usize = std::env::args().nth(2).map_or(2, |t| t.parse().unwrap());
    let t = Instant::now();
    let mut b = _core::bam::BamReader::open(std::path::Path::new(&path), threads).unwrap();
    let mut c = 0u64;
    while b.next_alignment().unwrap().is_some() {
        c += 1;
    }
    println!("{c} records in {:?} with {threads} workers", t.elapsed());
}
