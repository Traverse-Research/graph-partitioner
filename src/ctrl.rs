use crate::graph::NeighborPartInfo;
use crate::option::Options;
use crate::rng::Rng;
use crate::types::{Idx, Real};
use crate::util::pqueue::PQueue;

/// Scratch buffers shared by every coarsening level and every node of the
/// recursive-bisection tree. Coarsening runs to completion before the tree
/// recurses, so one set of buffers per `Control` is enough — and reusing them
/// is what keeps the bottom of the tree (a great many tiny graphs) from
/// hammering the allocator.
///
/// Buffers only ever grow, and callers must treat anything past what they wrote
/// as garbage. The one exception is `htable`, which every user leaves restored
/// to all `-1`.
#[derive(Default)]
pub struct Scratch {
    pub htable: Vec<i32>,
    pub coarse_adjacency: Vec<Idx>,
    pub coarse_edge_weights: Vec<Idx>,
    pub matching: Vec<Idx>,
    pub perm: Vec<Idx>,
    pub tperm: Vec<Idx>,
    pub degrees: Vec<Idx>,
    pub bucket_counts: Vec<usize>,
    /// Recycled priority queues. `PQueue::new` is the single largest source of
    /// big allocations on the refinement path — one heap plus one locator per
    /// queue, per level, per bisection node.
    pub pqueues: Vec<PQueue>,
    /// Free list of index vectors for function-scoped refinement scratch.
    /// Bounded by how many are outstanding at once (a handful), so it holds a
    /// handful of graph-sized buffers rather than reallocating them per level
    /// per bisection node.
    pub ivecs: Vec<Vec<Idx>>,
}

/// Grow `v` to at least `len`, leaving existing content untouched.
pub fn grow_to(v: &mut Vec<Idx>, len: usize) {
    if v.len() < len {
        v.resize(len, 0);
    }
}

/// Internal control structure holding parsed options and runtime state.
#[expect(dead_code)]
pub struct Control {
    pub op_type: Idx,
    pub obj_type: Idx,
    pub coarsen_type: Idx,
    pub init_part_type: Idx,
    pub refine_type: Idx,

    pub num_constraints: Idx,
    pub num_parts: Idx,
    pub num_cuts: Idx,
    pub num_separators: Idx,
    pub num_iter: Idx,
    pub num_init_parts: Idx,
    pub seed: Idx,
    pub minimize_connectivity: bool,
    pub force_contiguous: bool,
    pub compress: bool,
    pub cc_order: bool,
    pub prune_factor: Idx,
    pub imbalance_factor: Idx,
    pub disable_2hop: bool,
    pub debug_level: Idx,
    pub base_numbering: Idx,

    pub coarsen_to: Idx,

    pub imbalance_tols: Vec<Real>,
    pub target_part_weights: Vec<Real>,
    pub max_vertex_weight: Vec<Idx>,

    // 2-way balance multipliers: partition_ij_balance_multipliers[i*ncon+j] = inv_total_vertex_weight[j] / target_part_weights[i*ncon+j]
    pub partition_ij_balance_multipliers: Vec<Real>,

    pub rng: Rng,

    // K-way neighbor pool
    pub neighbor_pool: Vec<NeighborPartInfo>,
    pub neighbor_pool_pos: usize,

    pub scratch: Scratch,
}

impl Control {
    pub fn new(options: &Options, ncon: Idx, nparts: Idx, is_kway: bool) -> Self {
        let optype: Idx = if is_kway { 0 } else { 1 };
        let objtype = options.obj_type.map_or(0, |v| v.value());
        let ctype = options.coarsen_type.map_or(1, |v| v.value());
        let iptype = options.init_part_type.map_or(0, |v| v.value());
        let rtype = options
            .refine_type
            .map_or(if is_kway { 1 } else { 0 }, |v| v.value());
        let ncuts = options.num_cuts.unwrap_or(1);
        let nseps = options.num_separators.unwrap_or(1);
        let niter = options.num_iter.unwrap_or(10);
        let seed = options.seed.unwrap_or(-1);
        let minconn = options.minimize_connectivity.unwrap_or(false);
        let contig = options.force_contiguous.unwrap_or(false);
        let compress = options.compress.unwrap_or(false);
        let cc_order = options.cc_order.unwrap_or(false);
        let prune_factor = options.prune_factor.unwrap_or(0);
        let ufactor_default = if is_kway { 30 } else { 1 };
        let ufactor = options.imbalance_factor.unwrap_or(ufactor_default);
        let disable_2hop = options.disable_2hop.unwrap_or(false);
        let debug_level = options.debug_level.map_or(0, |v| v.value());
        let base_numbering = options.numbering.map_or(0, |v| v.value());

        let rng = Rng::new(seed);

        let imbalance_tols: Vec<Real> = (0..ncon as usize)
            .map(|_| 1.0 + 0.001 * ufactor as Real + 0.0000499)
            .collect();

        let target_part_weights = vec![1.0 / nparts as Real; (nparts * ncon) as usize];
        let max_vertex_weights = vec![0; ncon as usize];

        Control {
            op_type: optype,
            obj_type: objtype,
            coarsen_type: ctype,
            init_part_type: iptype,
            refine_type: rtype,
            num_constraints: ncon,
            num_parts: nparts,
            num_cuts: ncuts,
            num_separators: nseps,
            num_iter: niter,
            num_init_parts: -1,
            seed,
            minimize_connectivity: minconn,
            force_contiguous: contig,
            compress,
            cc_order,
            prune_factor,
            imbalance_factor: ufactor,
            disable_2hop,
            debug_level,
            base_numbering,
            coarsen_to: 0,
            imbalance_tols,
            target_part_weights,
            max_vertex_weight: max_vertex_weights,
            partition_ij_balance_multipliers: Vec::new(),
            rng,
            neighbor_pool: Vec::new(),
            neighbor_pool_pos: 0,
            scratch: Scratch::default(),
        }
    }

    pub fn set_target_part_weights(&mut self, target_part_weights: &[Real]) {
        self.target_part_weights = target_part_weights.to_vec();
    }

    pub fn set_ubvec(&mut self, ubvec: &[Real]) {
        self.imbalance_tols = ubvec.to_vec();
    }

    /// Allocate neighbor_pool for k-way refinement.
    pub fn init_neighbor_pool(&mut self, capacity: usize) {
        self.neighbor_pool = vec![NeighborPartInfo::default(); capacity];
        self.neighbor_pool_pos = 0;
    }

    /// Borrow an index vector whose first `len` elements are all `fill`.
    ///
    /// The vector may be longer than `len`; callers index it rather than
    /// iterating it. Buffers are never truncated, so they settle at the
    /// high-water mark instead of being re-grown (and re-memset) each time a
    /// smaller borrow shrinks them.
    pub fn take_ivec(&mut self, len: usize, fill: Idx) -> Vec<Idx> {
        let mut v = self.scratch.ivecs.pop().unwrap_or_default();
        if v.len() < len {
            v.resize(len, fill);
        }
        v[..len].fill(fill);
        v
    }

    /// Borrow an index vector of at least `len` elements, with arbitrary
    /// contents. For buffers the caller fully writes before reading, this
    /// skips a fill that `vec![0; len]` would get for free from the OS's
    /// zero pages but a recycled buffer would have to memset.
    pub fn take_ivec_uninit(&mut self, len: usize) -> Vec<Idx> {
        let mut v = self.scratch.ivecs.pop().unwrap_or_default();
        if v.len() < len {
            v.resize(len, 0);
        }
        v
    }

    /// Return an index vector to the pool. Skipping this is a missed reuse,
    /// not a bug.
    pub fn give_ivec(&mut self, v: Vec<Idx>) {
        self.scratch.ivecs.push(v);
    }

    /// Borrow a cleared priority queue from the pool.
    pub fn take_pqueue(&mut self, max_nodes: usize) -> PQueue {
        let mut pq = self.scratch.pqueues.pop().unwrap_or_default();
        pq.reset_for(max_nodes);
        pq
    }

    /// Return a queue to the pool. Skipping this is a missed reuse, not a bug.
    pub fn give_pqueue(&mut self, pq: PQueue) {
        self.scratch.pqueues.push(pq);
    }

    pub fn reset_neighbor_pool(&mut self) {
        self.neighbor_pool_pos = 0;
    }

    /// Get next chunk of nbrs from pool.
    /// Clamps nnbrs to min(nparts, nnbrs) matching C METIS cnbrpoolGetNext.
    pub fn alloc_neighbor_info(&mut self, nnbrs: usize) -> i32 {
        let clamped = nnbrs.min(self.num_parts as usize);
        let pos = self.neighbor_pool_pos;
        self.neighbor_pool_pos += clamped;
        // Grow pool if needed
        if self.neighbor_pool_pos > self.neighbor_pool.len() {
            self.neighbor_pool
                .resize(self.neighbor_pool_pos * 2, NeighborPartInfo::default());
        }
        pos as i32
    }

    /// Setup 2-way balance multipliers.
    pub fn setup_2way_balance_multipliers(
        &mut self,
        inv_total_vertex_weight: &[Real],
        target_part_weights2: &[Real],
    ) {
        let ncon = self.num_constraints as usize;
        self.partition_ij_balance_multipliers = vec![0.0; 2 * ncon];
        for i in 0..2 {
            for j in 0..ncon {
                if target_part_weights2[i * ncon + j] > 0.0 {
                    self.partition_ij_balance_multipliers[i * ncon + j] =
                        inv_total_vertex_weight[j] / target_part_weights2[i * ncon + j];
                } else {
                    self.partition_ij_balance_multipliers[i * ncon + j] = 0.0;
                }
            }
        }
    }

    /// Setup k-way balance multipliers.
    /// partition_ij_balance_multipliers[i*ncon+j] = inv_total_vertex_weight[j] / target_part_weights[i*ncon+j]
    pub fn setup_kway_balance_multipliers(&mut self, inv_total_vertex_weight: &[Real]) {
        let ncon = self.num_constraints as usize;
        let nparts = self.num_parts as usize;
        self.partition_ij_balance_multipliers = vec![0.0; nparts * ncon];
        for i in 0..nparts {
            for (j, &inv_weight) in inv_total_vertex_weight.iter().enumerate() {
                let idx = i * ncon + j;
                if self.target_part_weights[idx] > 0.0 {
                    self.partition_ij_balance_multipliers[idx] =
                        inv_weight / self.target_part_weights[idx];
                } else {
                    self.partition_ij_balance_multipliers[idx] = 0.0;
                }
            }
        }
    }
}
