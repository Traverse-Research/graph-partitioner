// Fast iteration harness for the meshlet-DAG hot path.
//
//   cargo run --release --example probe                 single thread, all sizes
//   cargo run --release --example probe -- --big        include the 320k mesh
//   cargo run --release --example probe -- --threads 32 contention regime
//
// Prints wall time, the edge cut (any behaviour change shows up immediately)
// and the number of heap allocations the run performed.
#[path = "../tests/fixtures.rs"]
mod fixtures;

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static ALLOCS: AtomicU64 = AtomicU64::new(0);
static BIG_ALLOCS: AtomicU64 = AtomicU64::new(0);
/// Windows' low-fragmentation heap only services blocks below ~16 KB; anything
/// larger goes through the heap's global lock, which is what serialises a
/// many-threaded cook.
const LFH_LIMIT: usize = 16 * 1024;
static LIVE: AtomicU64 = AtomicU64::new(0);
static PEAK: AtomicU64 = AtomicU64::new(0);

fn add_live(delta: i64) {
    let live = if delta >= 0 {
        LIVE.fetch_add(delta as u64, Ordering::Relaxed) + delta as u64
    } else {
        LIVE.fetch_sub((-delta) as u64, Ordering::Relaxed) - (-delta) as u64
    };
    PEAK.fetch_max(live, Ordering::Relaxed);
}

struct Counting;

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOCS.fetch_add(1, Ordering::Relaxed);
        if layout.size() >= LFH_LIMIT {
            BIG_ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        add_live(layout.size() as i64);
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        add_live(-(layout.size() as i64));
        unsafe { System.dealloc(ptr, layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        ALLOCS.fetch_add(1, Ordering::Relaxed);
        if new_size >= LFH_LIMIT {
            BIG_ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        add_live(new_size as i64 - layout.size() as i64);
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static A: Counting = Counting;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let big = args.iter().any(|a| a == "--big");
    let threads: usize = args
        .iter()
        .position(|a| a == "--threads")
        .and_then(|i| args.get(i + 1))
        .and_then(|s| s.parse().ok())
        .unwrap_or(1);

    let sides: &[usize] = if big {
        &[64, 128, 200, 566]
    } else {
        &[64, 128, 200]
    };

    let mut total = 0.0;
    for &side in sides {
        let (xadj, adjncy, adjwgt) = fixtures::meshlet_cluster_graph(side, side);
        let n = side * side;
        for div in [4i32, 32] {
            let nparts = (n as i32 / div).max(2);
            let before = ALLOCS.load(Ordering::Relaxed);
            let before_big = BIG_ALLOCS.load(Ordering::Relaxed);
            PEAK.store(LIVE.load(Ordering::Relaxed), Ordering::Relaxed);
            let t = Instant::now();

            let cuts: Vec<i32> = std::thread::scope(|s| {
                let handles: Vec<_> = (0..threads)
                    .map(|_| {
                        let (xadj, adjncy, adjwgt) = (&xadj, &adjncy, &adjwgt);
                        s.spawn(move || {
                            let mut part = vec![0i32; n];
                            graph_partitioner::Graph::new(1, nparts, xadj, adjncy)
                                .unwrap()
                                .set_edge_weights(adjwgt)
                                .seed(42)
                                .part_kway(&mut part)
                                .unwrap()
                        })
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });

            let el = t.elapsed();
            let allocs = (ALLOCS.load(Ordering::Relaxed) - before) / threads as u64;
            let big = (BIG_ALLOCS.load(Ordering::Relaxed) - before_big) / threads as u64;
            let peak_mb = PEAK.load(Ordering::Relaxed) as f64 / (1024.0 * 1024.0);
            total += el.as_secs_f64();
            assert!(
                cuts.windows(2).all(|w| w[0] == w[1]),
                "nondeterministic cut"
            );
            println!(
                "n={n:7} nparts={nparts:7} cut={:9} {:>12.3?}  {allocs:>10} allocs/part ({big} >=16K)  peak {peak_mb:.1} MB",
                cuts[0], el
            );
        }
    }
    println!("total {total:.3}s over {threads} thread(s)");
}
