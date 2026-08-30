//! Benchmarks at the shape the meshlet-DAG cook actually uses: a cluster
//! adjacency graph partitioned into `nvertices / 4` groups. Large `nparts`
//! means `CoarsenTo = 30 * nparts` exceeds the vertex count, so almost all the
//! time is spent in `mlevel_recursive_bisection` -> `coarsen_graph`, which is
//! what the production profile shows.

#[path = "../tests/fixtures.rs"]
mod fixtures;

use criterion::{criterion_group, criterion_main, BatchSize, BenchmarkId, Criterion, Throughput};
use fixtures::meshlet_cluster_graph;

fn bench_case(c: &mut Criterion, side: usize, samples: usize) {
    let (xadj, adjncy, adjwgt) = meshlet_cluster_graph(side, side);
    let n = side * side;

    let mut group = c.benchmark_group("meshlet_dag");
    group.throughput(Throughput::Elements(n as u64));
    group.sample_size(samples);

    for &div in &[4i32, 32] {
        let nparts = (n as i32 / div).max(2);
        let id = format!("{n}v_{nparts}p");
        group.bench_with_input(BenchmarkId::new("part_kway", id), &nparts, |b, &nparts| {
            b.iter_batched(
                || vec![0i32; n],
                |mut part| {
                    graph_partitioner::Graph::new(1, nparts, &xadj, &adjncy)
                        .unwrap()
                        .set_edge_weights(&adjwgt)
                        .seed(42)
                        .part_kway(&mut part)
                        .unwrap()
                },
                BatchSize::LargeInput,
            );
        });
    }

    group.finish();
}

fn bench_small(c: &mut Criterion) {
    bench_case(c, 128, 20);
}

fn bench_medium(c: &mut Criterion) {
    bench_case(c, 200, 10);
}

/// The largest mesh in the cook (17.7M tris -> 320k meshlets).
fn bench_large(c: &mut Criterion) {
    bench_case(c, 566, 10);
}

criterion_group!(benches, bench_small, bench_medium, bench_large);
criterion_main!(benches);
