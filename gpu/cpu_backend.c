/* The same work on the processor of a laptop: each function goes through
 * the threads of the kernel of the same name one after another. It is for
 * checking the arithmetic where there is no graphics processor, and is not
 * timed. */

#include "kernels.h"

void k_start(double *velocities, u64 particles, u32 k0, u32 k1) {
    for (u64 t = 0; t < particles; t++) start_of(velocities, t, k0, k1);
}

void k_shift(double *velocities, u64 particles, double x, double y, double z) {
    for (u64 t = 0; t < particles; t++) {
        velocities[OF_A_PARTICLE * t] -= x;
        velocities[OF_A_PARTICLE * t + 1] -= y;
        velocities[OF_A_PARTICLE * t + 2] -= z;
    }
}

void k_sums(const double *velocities, u64 particles, u64 stretches, double *out) {
    u64 length = (particles + stretches - 1) / stretches;
    for (u64 t = 0; t < stretches; t++) {
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from > particles) from = particles;
        sums_of_a_stretch(velocities, from, to, out + 9 * t);
    }
}

void k_round(double *velocities, u64 threads, u64 pairs_per_cell, u64 particles_per_cell, u32 bits,
             u64 key_of_the_order, int runs, const u64 *starts, const u64 *from_a,
             const u64 *from_b, u32 k0, u32 k1, u32 step, u32 what, int cost) {
    for (u64 t = 0; t < threads; t++)
        pair_of_a_round(velocities, t, pairs_per_cell, particles_per_cell, bits, key_of_the_order,
                        runs, starts, from_a, from_b, k0, k1, step, what, cost);
}

void k_cells_of_bird(double *velocities, u64 cells, u64 pairs_per_cell, u64 particles_per_cell,
                     u32 k0, u32 k1, u32 step, int cost) {
    for (u64 t = 0; t < cells; t++)
        cell_of_bird(velocities, t, pairs_per_cell, particles_per_cell, k0, k1, step, cost);
}

void k_pairs_of_bird(u64 threads, u64 pairs_per_cell, u64 particles_per_cell, u32 k0, u32 k1,
                     u32 step, u32 *first, u32 *second) {
    for (u64 t = 0; t < threads; t++)
        pair_of_bird(t, pairs_per_cell, particles_per_cell, k0, k1, step, first + t, second + t);
}

void k_claim(u64 threads, int some, const long long *left, const unsigned char *made, const u32 *first,
             const u32 *second, u32 *held_by) {
    for (u64 t = 0; t < threads; t++) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair]) claim_of_a_pair(pair, first, second, held_by);
    }
}

/* Returns the pairs made. */
u64 k_make(double *velocities, u64 threads, int some, const long long *left, unsigned char *made,
           const u32 *first, const u32 *second, u32 *held_by, u32 k0, u32 k1, u32 step, int cost) {
    u64 count = 0;
    for (u64 t = 0; t < threads; t++) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] &&
            make_if_held(velocities, pair, first, second, held_by, k0, k1, step, cost)) {
            made[pair] = 1;
            count++;
        }
    }
    return count;
}

void k_mark(u64 threads, int some, const long long *left, unsigned char *made, const u32 *first,
            const u32 *second, u32 *held_by) {
    for (u64 t = 0; t < threads; t++) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] && let_go_if_held(pair, first, second, held_by)) made[pair] = 2;
    }
}

void k_marked(double *velocities, u64 threads, const long long *marked, unsigned char *made,
              const u32 *first, const u32 *second, u32 k0, u32 k1, u32 step, int cost) {
    for (u64 t = 0; t < threads; t++) {
        u64 pair = (u64)marked[t];
        collision_of_bird(velocities, pair, first, second, k0, k1, step, cost);
        made[pair] = 1;
    }
}

void k_philox(u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, u32 *out) {
    philox(c0, c1, c2, c3, k0, k1, out);
}

void k_order(u64 particles, u32 bits, u64 key, u64 *out) {
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(key, bits, keys);
    for (u64 t = 0; t < particles; t++) out[t] = order_of(t, particles, bits, keys);
}

void k_orders(u64 samples, u64 particles, u32 bits, u64 p0, u64 p1, u64 p2, int how, u64 *out) {
    for (u64 t = 0; t < samples; t++) out[t] = places_of_an_order(t, particles, bits, p0, p1, p2, how);
}

/* The particles 2p and 2p + 1 collide for every p, by the collision that
 * is written out for one gas or by the one that is handed its gas. */
void k_collide(double *velocities, u64 pairs, int in_a_gas, u32 k0, u32 k1, int cost) {
    const double gas[GAS] = {(double)cost, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    for (u64 p = 0; p < pairs; p++) {
        if (in_a_gas)
            collide_in_a_gas(velocities, 0, 2 * p, 2 * p + 1, (u32)p, 0, 7, 0, k0, k1, gas);
        else
            collide(velocities, 2 * p, 2 * p + 1, (u32)p, 0, 7, 0, k0, k1, cost);
    }
}
