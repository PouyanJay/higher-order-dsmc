/* The kernels of a graphics processor: each calls one function of
 * kernels.h for each of its threads. This text is compiled after that of
 * kernels.h, as one piece. */

#define THREAD ((u64)blockIdx.x * blockDim.x + threadIdx.x)

extern "C" {

__global__ void k_start(double *velocities, u64 particles, u32 k0, u32 k1) {
    u64 t = THREAD;
    if (t < particles) start_of(velocities, t, k0, k1);
}

__global__ void k_shift(double *velocities, u64 particles, double x, double y, double z) {
    u64 t = THREAD;
    if (t < particles) {
        velocities[OF_A_PARTICLE * t] -= x;
        velocities[OF_A_PARTICLE * t + 1] -= y;
        velocities[OF_A_PARTICLE * t + 2] -= z;
    }
}

__global__ void k_sums(const double *velocities, u64 particles, u64 stretches, double *out) {
    u64 t = THREAD;
    if (t < stretches) {
        u64 length = (particles + stretches - 1) / stretches;
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from > particles) from = particles;
        sums_of_a_stretch(velocities, from, to, out + 9 * t);
    }
}

__global__ void k_round(double *velocities, u64 threads, u64 pairs_per_cell,
                        u64 particles_per_cell, u32 bits, u64 key_of_the_order, int runs,
                        const u64 *starts, const u64 *from_a, const u64 *from_b, u32 k0, u32 k1,
                        u32 step, u32 what, int cost) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_a_round(velocities, t, pairs_per_cell, particles_per_cell, bits, key_of_the_order,
                        runs, starts, from_a, from_b, k0, k1, step, what, cost);
}

__global__ void k_cells_of_bird(double *velocities, u64 cells, u64 pairs_per_cell,
                                u64 particles_per_cell, u32 k0, u32 k1, u32 step, int cost) {
    u64 t = THREAD;
    if (t < cells) cell_of_bird(velocities, t, pairs_per_cell, particles_per_cell, k0, k1, step, cost);
}

__global__ void k_pairs_of_bird(u64 threads, u64 pairs_per_cell, u64 particles_per_cell, u32 k0,
                                u32 k1, u32 step, u32 *first, u32 *second) {
    u64 t = THREAD;
    if (t < threads)
        pair_of_bird(t, pairs_per_cell, particles_per_cell, k0, k1, step, first + t, second + t);
}

/* With `some`, `left` is the pairs not yet made; without it every pair is
 * gone through, and `left` is not read. */
__global__ void k_claim(u64 threads, int some, const long long *left, const unsigned char *made,
                        const u32 *first, const u32 *second, u32 *held_by) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair]) claim_of_a_pair(pair, first, second, held_by);
    }
}

__global__ void k_make(double *velocities, u64 threads, int some, const long long *left,
                       unsigned char *made, const u32 *first, const u32 *second, u32 *held_by,
                       u32 k0, u32 k1, u32 step, int cost) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] &&
            make_if_held(velocities, pair, first, second, held_by, k0, k1, step, cost))
            made[pair] = 1;
    }
}

/* A pair marked 2 is to be made in this batch; `k_made` makes it. */
__global__ void k_mark(u64 threads, int some, const long long *left, unsigned char *made,
                       const u32 *first, const u32 *second, u32 *held_by) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] && let_go_if_held(pair, first, second, held_by)) made[pair] = 2;
    }
}

__global__ void k_marked(double *velocities, u64 threads, const long long *marked,
                         unsigned char *made, const u32 *first, const u32 *second, u32 k0, u32 k1,
                         u32 step, int cost) {
    u64 t = THREAD;
    if (t < threads) {
        u64 pair = (u64)marked[t];
        collision_of_bird(velocities, pair, first, second, k0, k1, step, cost);
        made[pair] = 1;
    }
}

__global__ void k_philox(u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, u32 *out) {
    if (THREAD == 0) philox(c0, c1, c2, c3, k0, k1, out);
}

__global__ void k_order(u64 particles, u32 bits, u64 key, u64 *out) {
    u64 t = THREAD;
    if (t < particles) {
        u32 keys[MOST_ROUNDS];
        keys_of_the_order(key, bits, keys);
        out[t] = order_of(t, particles, bits, keys);
    }
}

__global__ void k_orders(u64 samples, u64 particles, u32 bits, u64 p0, u64 p1, u64 p2, int how,
                         u64 *out) {
    u64 t = THREAD;
    if (t < samples) out[t] = places_of_an_order(t, particles, bits, p0, p1, p2, how);
}

}
