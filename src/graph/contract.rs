use crate::ctrl::{grow_to, Control, Scratch};
use crate::graph::setup::setup_graph_total_vertex_weight;
use crate::graph::GraphData;
use crate::types::Idx;

/// Upper bound on the edge-merging hash table, matching C METIS's HTLENGTH.
const MAX_HTLENGTH: usize = 1 << 13; // 8192

/// Build a coarsened graph from `graph.coarse_map` and `matching`.
pub fn create_coarse_graph(
    ctrl: &mut Control,
    graph: &GraphData,
    matching: &[Idx],
    cnum_vertices: Idx,
) -> GraphData {
    let num_vertices = graph.num_vertices as usize;
    let ncon = graph.num_constraints as usize;
    let cnum_vertices_usize = cnum_vertices as usize;

    // Only one coarse vertex's neighbourhood is resident in the table at a
    // time, so twice the coarse vertex count is always at most half full.
    // Sizing to the graph instead of a fixed 8192 keeps the probe sequence in
    // L1 and, more importantly, avoids touching 32 KB per call on the many tiny
    // graphs at the bottom of the recursive-bisection tree. The output is
    // unaffected: coarse edges are appended in encounter order regardless of
    // where they hash.
    let table_len = cnum_vertices_usize
        .saturating_mul(2)
        .next_power_of_two()
        .clamp(64, MAX_HTLENGTH);
    let mask = table_len - 1;

    let mut cg = GraphData::new();
    cg.num_vertices = cnum_vertices;
    cg.num_constraints = graph.num_constraints;

    let mut cxadj = vec![0 as Idx; cnum_vertices_usize + 1];
    let mut cvertex_weights = vec![0 as Idx; cnum_vertices_usize * ncon];
    let mut cvertex_sizes = vec![0 as Idx; cnum_vertices_usize];

    let Scratch {
        htable,
        coarse_adjacency: cadjacency,
        coarse_edge_weights: cedge_weights,
        ..
    } = &mut ctrl.scratch;

    // The contracted graph has at most as many edges as the fine one, plus the
    // self-loop sentinel.
    let max_edges = graph.num_edges as usize + 1;
    grow_to(cadjacency, max_edges);
    grow_to(cedge_weights, max_edges);
    // Every user leaves htable all -1, so growing it is enough.
    if htable.len() < table_len {
        htable.resize(table_len, -1);
    }

    let mut cnum_edges: usize = 0;

    for (v, &partner) in matching[..num_vertices].iter().enumerate() {
        let u = partner as usize;
        if u < v {
            continue; // Already processed as part of the pair
        }

        let cv = graph.coarse_map[v] as usize;

        // Accumulate vertex weights
        for j in 0..ncon {
            cvertex_weights[cv * ncon + j] += graph.vertex_weights[v * ncon + j];
        }
        cvertex_sizes[cv] += graph.vertex_sizes[v];
        if v != u {
            for j in 0..ncon {
                cvertex_weights[cv * ncon + j] += graph.vertex_weights[u * ncon + j];
            }
            cvertex_sizes[cv] += graph.vertex_sizes[u];
        }

        // Edge merging using hash table
        let edge_start = cnum_edges;

        // Seed with self-loop sentinel
        let hk = cv & mask;
        htable[hk] = cnum_edges as i32;
        cadjacency[cnum_edges] = cv as Idx;
        cedge_weights[cnum_edges] = 0;
        cnum_edges += 1;

        // Edges of v, then those of u when v has a distinct matching partner
        let ends: &[usize] = if v == u { &[v] } else { &[v, u] };
        for &w in ends {
            let range = graph.xadj[w] as usize..graph.xadj[w + 1] as usize;
            let w_adj = &graph.adjacency[range.clone()];
            let w_ewgt = &graph.edge_weights[range];
            for (&neighbor, &ew) in w_adj.iter().zip(w_ewgt) {
                let k = graph.coarse_map[neighbor as usize] as usize;
                let mut kk = k & mask;

                // Linear probe to find k or an empty slot
                loop {
                    let hv = htable[kk];
                    if hv == -1 {
                        // New neighbor
                        htable[kk] = cnum_edges as i32;
                        cadjacency[cnum_edges] = k as Idx;
                        cedge_weights[cnum_edges] = ew;
                        cnum_edges += 1;
                        break;
                    } else if cadjacency[hv as usize] == k as Idx {
                        // Existing neighbor, accumulate weight
                        cedge_weights[hv as usize] += ew;
                        break;
                    }
                    kk = (kk + 1) & mask;
                }
            }
        }

        // Clean up hash table (LIFO order for linear-probe correctness)
        for j in (edge_start..cnum_edges).rev() {
            let k = cadjacency[j] as usize;
            let mut kk = k & mask;
            loop {
                if htable[kk] != -1 && cadjacency[htable[kk] as usize] as usize == k {
                    htable[kk] = -1;
                    break;
                }
                kk = (kk + 1) & mask;
            }
        }

        // Remove self-loop (at edge_start position)
        cnum_edges -= 1;
        if edge_start < cnum_edges {
            cadjacency[edge_start] = cadjacency[cnum_edges];
            cedge_weights[edge_start] = cedge_weights[cnum_edges];
        }
        cxadj[cv + 1] = cnum_edges as Idx;
    }

    cg.xadj = cxadj;
    cg.adjacency = cadjacency[..cnum_edges].to_vec();
    cg.edge_weights = cedge_weights[..cnum_edges].to_vec();
    cg.vertex_weights = cvertex_weights;
    cg.vertex_sizes = cvertex_sizes;
    cg.num_edges = cnum_edges as Idx;
    // `label` stays empty: coarse graphs are only consumed by coarsening and
    // refinement, neither of which reads labels.

    setup_graph_total_vertex_weight(&mut cg);

    cg
}
