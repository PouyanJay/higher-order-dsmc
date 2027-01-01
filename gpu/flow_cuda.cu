/* The kernels of a flow on a graphics processor. This text comes after
 * those of kernels.h, kernels_cuda.cu and flow_kernels.h, as one piece.
 *
 * Putting the particles side by side cell by cell is done by counting:
 * how many each cell holds, from which where each cell begins, and then
 * every particle to the next free place of its cell. A billion threads
 * that each add one to the count of a few cells would wait on one
 * another, so the 256 threads of a block count among themselves first, in
 * a small table of their own, and the block then adds to each cell once.
 * The particles of a cell end in no set order, which the collisions do
 * not need: they put the cell in a random order of their own.
 */

#define SLOTS 64
#define NO_CELL 0xFFFFFFFFu

/* The place of a cell in the table of a block, or -1 if the table has no
 * room for it; the particle then goes to its cell on its own. */
__device__ __forceinline__ int slot_of(u32 *cells, u32 cell) {
    u32 at = cell & (SLOTS - 1);
    for (int tries = 0; tries < 8; tries++) {
        u32 was = atomicCAS(cells + at, NO_CELL, cell);
        if (was == NO_CELL || was == cell) return (int)at;
        at = (at + 1) & (SLOTS - 1);
    }
    return -1;
}

extern "C" {

__global__ void k_flow_start(double *x, double *z, unsigned char *kinds, double *velocities,
                             u64 particles, const double *flow, const double *given, u32 k0,
                             u32 k1) {
    u64 t = THREAD;
    if (t < particles) start_of_a_flow(x, z, kinds, velocities, t, flow, given, k0, k1);
}

/* Flight, and the count of each cell. The number after the last cell
 * counts the particles that a wall sent as a beam, or those in the store
 * of a stream. `starts` is where the cells began before the flight. */
__global__ void k_flow_move(double *x, double *z, const unsigned char *kinds, double *velocities,
                            u64 particles, u64 cells_in_all, const double *flow, double time_step,
                            u32 step, u32 k0, u32 k1, u32 *count, const u32 *starts,
                            double *surface) {
    __shared__ u32 cells[SLOTS];
    __shared__ u32 counts[SLOTS];
    if (threadIdx.x < SLOTS) {
        cells[threadIdx.x] = NO_CELL;
        counts[threadIdx.x] = 0;
    }
    __syncthreads();
    u64 t = THREAD;
    if (t < particles) {
        u32 cell = moved(x, z, kinds, velocities, t, flow, time_step, step, k0, k1,
                         count + cells_in_all, starts[cells_in_all], surface);
        int slot = slot_of(cells, cell);
        if (slot >= 0)
            atomicAdd(counts + slot, 1u);
        else
            atomicAdd(count + cell, 1u);
    }
    __syncthreads();
    if (threadIdx.x < SLOTS && cells[threadIdx.x] != NO_CELL)
        atomicAdd(count + cells[threadIdx.x], counts[threadIdx.x]);
}

__global__ void k_flow_look(const double *velocities, const u32 *starts, u64 cells,
                            double *table) {
    u64 t = THREAD;
    if (t < cells) look_into_a_cell(velocities, starts, t, table);
}

/* Every particle to a place of its cell. `next` holds the next free place
 * of each cell, and ends as the place after its last. */
__global__ void k_flow_scatter(const double *x, const double *z, const unsigned char *kinds,
                               const double *velocities, u64 particles, const double *flow,
                               u32 *next, double *x_out, double *z_out, unsigned char *kinds_out,
                               double *v_out) {
    __shared__ u32 cells[SLOTS];
    __shared__ u32 counts[SLOTS];
    __shared__ u32 from[SLOTS];
    if (threadIdx.x < SLOTS) {
        cells[threadIdx.x] = NO_CELL;
        counts[threadIdx.x] = 0;
    }
    __syncthreads();
    u64 t = THREAD;
    int slot = -1;
    u32 cell = 0, rank = 0;
    if (t < particles) {
        cell = cell_at(x, z, t, flow);
        slot = slot_of(cells, cell);
        if (slot >= 0) rank = atomicAdd(counts + slot, 1u);
    }
    __syncthreads();
    if (threadIdx.x < SLOTS && cells[threadIdx.x] != NO_CELL)
        from[threadIdx.x] = atomicAdd(next + cells[threadIdx.x], counts[threadIdx.x]);
    __syncthreads();
    if (t < particles) {
        u64 to = slot >= 0 ? from[slot] + rank : atomicAdd(next + cell, 1u);
        x_out[to] = x[t];
        if (flow[ALONG] > 1.0) z_out[to] = z[t];
        if (flow[KINDS_IN_THE_FLOW] > 1.0) kinds_out[to] = kinds[t];
        v_out[OF_A_PARTICLE * to] = velocities[OF_A_PARTICLE * t];
        v_out[OF_A_PARTICLE * to + 1] = velocities[OF_A_PARTICLE * t + 1];
        v_out[OF_A_PARTICLE * to + 2] = velocities[OF_A_PARTICLE * t + 2];
#ifdef HDSMC_MOLECULES
        /* And its turning. */
        v_out[OF_A_PARTICLE * to + 3] = velocities[OF_A_PARTICLE * t + 3];
        v_out[OF_A_PARTICLE * to + 4] = velocities[OF_A_PARTICLE * t + 4];
        v_out[OF_A_PARTICLE * to + 5] = velocities[OF_A_PARTICLE * t + 5];
#endif
    }
}

__global__ void k_flow_sums(const double *x, const double *z, const unsigned char *kinds,
                            const double *velocities, const u32 *starts, u64 particles,
                            u64 stretches, const double *flow, double *table) {
    u64 t = THREAD;
    if (t < stretches) {
        u64 length = (particles + stretches - 1) / stretches;
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from < to) sums_of_the_rows(x, z, kinds, velocities, starts, from, to, flow, table);
    }
}

__global__ void k_flow_in_the_cells(const double *x, const double *z, const double *velocities,
                                    u64 particles, u64 stretches, const double *flow,
                                    double *of_the_cells) {
    u64 t = THREAD;
    if (t < stretches) {
        u64 length = (particles + stretches - 1) / stretches;
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from < to) first_component_in_the_cells(x, z, velocities, from, to, flow, of_the_cells);
    }
}

__global__ void k_flow_velocities(const double *x, const double *velocities, u64 particles,
                                  const double *how, u32 across, u32 bins, u32 *table) {
    u64 t = THREAD;
    if (t < particles)
        count_by_place_and_velocity(x[t], velocities + OF_A_PARTICLE * t, how, across, bins, table);
}

__global__ void k_flow_owed(double *kept, u64 cells, const double *scheme, u32 k0, u32 k1) {
    u64 t = THREAD;
    if (t < cells) owed_at_the_start(kept + KEPT * t, t, scheme, k0, k1);
}

__global__ void k_flow_parts(const u32 *starts, const double *kept, u64 cells,
                             const double *scheme, u32 *parts) {
    u64 t = THREAD;
    if (t < cells)
        parts[t] = parts_for_a_cell(starts[t + 1] - starts[t], t, scheme, kept + KEPT * t);
}

__global__ void k_flow_plan(const u32 *starts, double *kept, u32 *made, u64 cells,
                            const double *scheme) {
    u64 t = THREAD;
    if (t < cells)
        plan_of_a_cell(starts[t + 1] - starts[t], t, scheme, kept + KEPT * t, made + 4 * t);
}

__global__ void k_flow_round(double *velocities, const unsigned char *kinds, const u32 *starts,
                             const u32 *made, u64 threads, u64 slots, int order, int round, u64 key,
                             u32 part, u32 step, u32 k0, u32 k1, const double *gas) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_a_slot(velocities, kinds, starts, made, t, slots, order, round, key, part, step, k0,
                       k1, gas);
}

__global__ void k_flow_round_packed(double *velocities, const unsigned char *kinds,
                                    const u32 *starts, const u32 *made, const u32 *before,
                                    u64 threads, u64 cells, int order, int round, u64 key, u32 part,
                                    u32 step, u32 k0, u32 k1, const double *gas) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round,
                                key, part, step, k0, k1, gas);
}

__global__ void k_flow_cells(double *velocities, const unsigned char *kinds, const u32 *starts,
                             double *kept, u64 cells, const double *scheme, u64 key, u32 step,
                             u32 k0, u32 k1, const double *gas) {
    u64 t = THREAD;
    if (t < cells)
        rounds_of_a_cell(velocities, kinds, starts, kept, t, scheme, key, step, k0, k1, gas);
}

__global__ void k_flow_pairs_of_bird(const u32 *starts, const u32 *made, const u32 *before,
                                     u64 threads, u64 slots, u32 k0, u32 k1, u32 step, u32 *first,
                                     u32 *second) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_bird_of_a_slot(starts, made, before, t, slots, k0, k1, step, first, second);
}

__global__ void k_flow_cells_of_bird(double *velocities, const unsigned char *kinds,
                                     const u32 *starts, const u32 *made, const u32 *before,
                                     u64 cells, u32 most, u32 k0, u32 k1, u32 step,
                                     const double *gas) {
    u64 t = THREAD;
    if (t < cells)
        cell_of_bird_in_a_flow(velocities, kinds, starts, made, before, t, most, k0, k1, step, gas);
}

/* Bird's batches (kernels_cuda.cu) in a gas that is given. */
__global__ void k_flow_make(double *velocities, const unsigned char *kinds, u64 threads, int some,
                            const long long *left, unsigned char *made, const u32 *first,
                            const u32 *second, u32 *held_by, u32 k0, u32 k1, u32 step,
                            const double *gas) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] && make_in_a_gas_if_held(velocities, kinds, pair, first, second, held_by,
                                                 k0, k1, step, gas))
            made[pair] = 1;
    }
}

__global__ void k_flow_turned_down(const double *velocities, const unsigned char *kinds,
                                   u64 threads, int some, const long long *left,
                                   unsigned char *made, const u32 *first, const u32 *second,
                                   u32 k0, u32 k1, u32 step, const double *gas) {
    u64 t = THREAD;
    if (t < threads)
        turn_down_if_marked(velocities, kinds, some ? (u64)left[t] : t, first, second, made, k0,
                            k1, step, gas);
}

__global__ void k_flow_round_tested(const double *velocities, const unsigned char *kinds,
                                    const u32 *starts, const u32 *made, const u32 *before,
                                    u64 threads, u64 cells, int order, int round, u64 key, u32 part,
                                    u32 step, u32 k0, u32 k1, const double *gas,
                                    unsigned char *passed) {
    u64 t = THREAD;
    if (t < threads)
        test_of_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round,
                                key, part, step, k0, k1, gas, passed);
}

__global__ void k_flow_round_of_the_passed(double *velocities, const unsigned char *kinds,
                                           const u32 *starts, const u32 *made, const u32 *before,
                                           u64 threads, const long long *passed, u64 cells,
                                           int order, int round, u64 key, u32 part, u32 step,
                                           u32 k0, u32 k1, const double *gas) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_a_packed_thread(velocities, kinds, starts, made, before, (u64)passed[t], cells,
                                order, round, key, part, step, k0, k1, gas);
}

__global__ void k_flow_round_asked(const double *velocities, const unsigned char *kinds,
                                   const u32 *starts, const u32 *made, const u32 *before,
                                   u64 threads, u64 cells, int order, int round, u64 key, u32 part,
                                   u32 step, u32 k0, u32 k1, const double *gas, int held,
                                   u32 *turns, const u32 *served, u32 *passed, CARRIED *next,
                                   u32 *counts, u32 passed_before, u32 written_before) {
    u64 t = THREAD;
    if (t < threads)
        ask_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round, key,
                            part, step, k0, k1, gas, held, turns, served, passed, next, counts,
                            passed_before, written_before);
}

/* The carried pairs and the pairs of a round that passed, side by side:
 * the first `carried_before` threads go on with a carried pair each, and
 * of the others as many as pairs passed make one each. */
__global__ void k_flow_round_unwaited(double *velocities, const unsigned char *kinds,
                                      const u32 *starts, const u32 *made, const u32 *before,
                                      u64 threads, u64 carried_before, const u32 *passed,
                                      u64 cells, int order, int round, u64 key, u32 part, u32 step,
                                      u32 k0, u32 k1, const double *gas, int budget, u32 *turns,
                                      const u32 *served, CARRIED *carried, CARRIED *next,
                                      u32 *counts, u32 passed_before, u32 written_before) {
    u64 t = THREAD;
    if (t >= threads) return;
    if (t < carried_before) {
        go_on_with(velocities, kinds, carried + t, served, step, k0, k1, gas, budget);
        return;
    }
    u64 number = t - carried_before;
    if (number >= (u32)(counts[PASSED] - passed_before)) return;
    pair_for_a_while(velocities, kinds, starts, made, before, (u64)passed[number], cells, order,
                     round, key, part, step, k0, k1, gas, budget, turns, next, counts,
                     written_before);
}

__global__ void k_flow_carried(double *velocities, const unsigned char *kinds, u64 threads,
                               u32 step, u32 k0, u32 k1, const double *gas, int budget,
                               const u32 *served, CARRIED *carried) {
    u64 t = THREAD;
    if (t < threads) go_on_with(velocities, kinds, carried + t, served, step, k0, k1, gas, budget);
}

__global__ void k_flow_let_go(u64 threads, const CARRIED *carried, u32 *served, CARRIED *next,
                              u32 *counts, u32 written_before) {
    u64 t = THREAD;
    if (t < threads) let_go_of(carried + t, served, next, counts, written_before);
}

__global__ void k_flow_marked(double *velocities, const unsigned char *kinds, u64 threads,
                              const long long *marked, unsigned char *made, const u32 *first,
                              const u32 *second, u32 k0, u32 k1, u32 step, const double *gas) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = (u64)marked[t];
        collision_of_bird_in_a_gas(velocities, kinds, pair, first, second, k0, k1, step, gas);
        made[pair] = 1;
    }
}

#ifdef HDSMC_MOLECULES
__global__ void k_flow_pull_of_molecules(const double *places, u64 threads, const double *gas,
                                         double *out) {
    u64 t = THREAD;
    if (t < threads) pull_for_the_checks(places, t, gas, out);
}

__global__ void k_flow_paths_of_molecules(double *states, const double *energies, u64 threads,
                                          const double *gas, int budget, int *steps) {
    u64 t = THREAD;
    if (t < threads) path_for_the_checks(states, energies, t, gas, budget, steps);
}

__global__ void k_flow_pairs_of_molecules(double *velocities, const unsigned char *kinds,
                                          u64 threads, u32 k0, u32 k1, const double *gas,
                                          int *steps) {
    u64 t = THREAD;
    if (t < threads) pair_for_the_checks(velocities, kinds, t, k0, k1, gas, steps);
}
#endif

}
