/* The kernels of a flow on the processor of a laptop, one element after
 * another, for checking. Here the particles of a cell keep the order that
 * they came in. */

#include "cpu_backend.c"
#include "flow_kernels.h"

void k_flow_start(double *x, double *z, unsigned char *kinds, double *velocities, u64 particles,
                  const double *flow, const double *given, u32 k0, u32 k1) {
    for (u64 t = 0; t < particles; t++)
        start_of_a_flow(x, z, kinds, velocities, t, flow, given, k0, k1);
}

/* The number after the last cell counts the particles that a wall sent as
 * a beam, or those in the store of a stream. */
void k_flow_move(double *x, double *z, const unsigned char *kinds, double *velocities,
                 u64 particles, u64 cells_in_all, const double *flow, double time_step, u32 step,
                 u32 k0, u32 k1, u32 *count, const u32 *starts, double *surface) {
    for (u64 t = 0; t < particles; t++)
        count[moved(x, z, kinds, velocities, t, flow, time_step, step, k0, k1,
                    count + cells_in_all, starts[cells_in_all], surface)]++;
}

void k_flow_look(const double *velocities, const u32 *starts, u64 cells, double *table) {
    for (u64 t = 0; t < cells; t++) look_into_a_cell(velocities, starts, t, table);
}

/* Where each cell begins, from its count: `starts` has one number more
 * than there are cells. */
void k_flow_starts(const u32 *count, u64 cells, u32 *starts) {
    starts[0] = 0;
    for (u64 c = 0; c < cells; c++) starts[c + 1] = starts[c] + count[c];
}

void k_flow_scatter(const double *x, const double *z, const unsigned char *kinds,
                    const double *velocities, u64 particles, const double *flow, u32 *next,
                    double *x_out, double *z_out, unsigned char *kinds_out, double *v_out) {
    for (u64 t = 0; t < particles; t++) {
        u64 to = next[cell_at(x, z, t, flow)]++;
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

void k_flow_sums(const double *x, const double *z, const unsigned char *kinds,
                 const double *velocities, const u32 *starts, u64 particles, u64 stretches,
                 const double *flow, double *table) {
    u64 length = (particles + stretches - 1) / stretches;
    for (u64 t = 0; t < stretches; t++) {
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from < to) sums_of_the_rows(x, z, kinds, velocities, starts, from, to, flow, table);
    }
}

void k_flow_in_the_cells(const double *x, const double *z, const double *velocities, u64 particles,
                         u64 stretches, const double *flow, double *of_the_cells) {
    u64 length = (particles + stretches - 1) / stretches;
    for (u64 t = 0; t < stretches; t++) {
        u64 from = t * length;
        u64 to = from + length < particles ? from + length : particles;
        if (from < to) first_component_in_the_cells(x, z, velocities, from, to, flow, of_the_cells);
    }
}

void k_flow_velocities(const double *x, const double *velocities, u64 particles, const double *how,
                       u32 across, u32 bins, u32 *table) {
    for (u64 t = 0; t < particles; t++)
        count_by_place_and_velocity(x[t], velocities + OF_A_PARTICLE * t, how, across, bins, table);
}

void k_flow_owed(double *kept, u64 cells, const double *scheme, u32 k0, u32 k1) {
    for (u64 t = 0; t < cells; t++) owed_at_the_start(kept + KEPT * t, t, scheme, k0, k1);
}

u32 k_flow_parts(const u32 *starts, const double *kept, u64 cells, const double *scheme) {
    u32 most = 1;
    for (u64 t = 0; t < cells; t++) {
        u32 parts = parts_for_a_cell(starts[t + 1] - starts[t], t, scheme, kept + KEPT * t);
        if (parts > most) most = parts;
    }
    return most;
}

void k_flow_plan(const u32 *starts, double *kept, u32 *made, u64 cells, const double *scheme) {
    for (u64 t = 0; t < cells; t++)
        plan_of_a_cell(starts[t + 1] - starts[t], t, scheme, kept + KEPT * t, made + 4 * t);
}

void k_flow_round(double *velocities, const unsigned char *kinds, const u32 *starts,
                  const u32 *made, u64 threads, u64 slots, int order, int round, u64 key, u32 part,
                  u32 step, u32 k0, u32 k1, const double *gas) {
    for (u64 t = 0; t < threads; t++)
        pair_of_a_slot(velocities, kinds, starts, made, t, slots, order, round, key, part, step, k0,
                       k1, gas);
}

void k_flow_cells(double *velocities, const unsigned char *kinds, const u32 *starts, double *kept,
                  u64 cells, const double *scheme, u64 key, u32 step, u32 k0, u32 k1,
                  const double *gas) {
    for (u64 t = 0; t < cells; t++)
        rounds_of_a_cell(velocities, kinds, starts, kept, t, scheme, key, step, k0, k1, gas);
}

void k_flow_pairs_of_bird(const u32 *starts, const u32 *made, const u32 *before, u64 threads,
                          u64 slots, u32 k0, u32 k1, u32 step, u32 *first, u32 *second) {
    for (u64 t = 0; t < threads; t++)
        pair_of_bird_of_a_slot(starts, made, before, t, slots, k0, k1, step, first, second);
}

void k_flow_cells_of_bird(double *velocities, const unsigned char *kinds, const u32 *starts,
                          const u32 *made, const u32 *before, u64 cells, u32 most, u32 k0, u32 k1,
                          u32 step, const double *gas) {
    for (u64 t = 0; t < cells; t++)
        cell_of_bird_in_a_flow(velocities, kinds, starts, made, before, t, most, k0, k1, step, gas);
}

/* Bird's batches (cpu_backend.c) in a gas that is given. Returns the
 * pairs made. */
u64 k_flow_make(double *velocities, const unsigned char *kinds, u64 threads, int some,
                const long long *left, unsigned char *made, const u32 *first, const u32 *second,
                u32 *held_by, u32 k0, u32 k1, u32 step, const double *gas) {
    u64 count = 0;
    for (u64 t = 0; t < threads; t++) {
        u64 pair = some ? (u64)left[t] : t;
        if (!made[pair] && make_in_a_gas_if_held(velocities, kinds, pair, first, second, held_by,
                                                 k0, k1, step, gas)) {
            made[pair] = 1;
            count++;
        }
    }
    return count;
}

void k_flow_marked(double *velocities, const unsigned char *kinds, u64 threads,
                   const long long *marked, unsigned char *made, const u32 *first,
                   const u32 *second, u32 k0, u32 k1, u32 step, const double *gas) {
    for (u64 t = 0; t < threads; t++) {
        u64 pair = (u64)marked[t];
        collision_of_bird_in_a_gas(velocities, kinds, pair, first, second, k0, k1, step, gas);
        made[pair] = 1;
    }
}

void k_flow_turned_down(const double *velocities, const unsigned char *kinds, u64 threads,
                        int some, const long long *left, unsigned char *made, const u32 *first,
                        const u32 *second, u32 k0, u32 k1, u32 step, const double *gas) {
    for (u64 t = 0; t < threads; t++)
        turn_down_if_marked(velocities, kinds, some ? (u64)left[t] : t, first, second, made, k0,
                            k1, step, gas);
}

/* What the host of a graphics processor does with its own tools. */

/* The most that any cell has in one column of `made`. */
u32 k_flow_most(const u32 *made, u64 cells, int column) {
    u32 most = 0;
    for (u64 c = 0; c < cells; c++)
        if (made[4 * c + column] > most) most = made[4 * c + column];
    return most;
}

/* The pairs of the cells before each, and the pairs of them all. */
u64 k_flow_before(const u32 *made, u64 cells, int column, u32 *before) {
    u64 pairs = 0;
    for (u64 c = 0; c < cells; c++) {
        before[c] = (u32)pairs;
        pairs += made[4 * c + column];
    }
    before[cells] = (u32)pairs;
    return pairs;
}

void k_flow_round_packed(double *velocities, const unsigned char *kinds, const u32 *starts,
                         const u32 *made, const u32 *before, u64 threads, u64 cells, int order,
                         int round, u64 key, u32 part, u32 step, u32 k0, u32 k1,
                         const double *gas) {
    for (u64 t = 0; t < threads; t++)
        pair_of_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round,
                                key, part, step, k0, k1, gas);
}

void k_flow_round_tested(const double *velocities, const unsigned char *kinds, const u32 *starts,
                         const u32 *made, const u32 *before, u64 threads, u64 cells, int order,
                         int round, u64 key, u32 part, u32 step, u32 k0, u32 k1, const double *gas,
                         unsigned char *passed) {
    for (u64 t = 0; t < threads; t++)
        test_of_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round,
                                key, part, step, k0, k1, gas, passed);
}

void k_flow_round_of_the_passed(double *velocities, const unsigned char *kinds, const u32 *starts,
                                const u32 *made, const u32 *before, u64 threads,
                                const long long *passed, u64 cells, int order, int round, u64 key,
                                u32 part, u32 step, u32 k0, u32 k1, const double *gas) {
    for (u64 t = 0; t < threads; t++)
        pair_of_a_packed_thread(velocities, kinds, starts, made, before, (u64)passed[t], cells,
                                order, round, key, part, step, k0, k1, gas);
}

void k_flow_round_asked(const double *velocities, const unsigned char *kinds, const u32 *starts,
                        const u32 *made, const u32 *before, u64 threads, u64 cells, int order,
                        int round, u64 key, u32 part, u32 step, u32 k0, u32 k1, const double *gas,
                        int held, u32 *turns, const u32 *served, u32 *passed, CARRIED *next,
                        u32 *counts, u32 passed_before, u32 written_before) {
    for (u64 t = 0; t < threads; t++)
        ask_a_packed_thread(velocities, kinds, starts, made, before, t, cells, order, round, key,
                            part, step, k0, k1, gas, held, turns, served, passed, next, counts,
                            passed_before, written_before);
}

void k_flow_round_unwaited(double *velocities, const unsigned char *kinds, const u32 *starts,
                           const u32 *made, const u32 *before, u64 threads, u64 carried_before,
                           const u32 *passed, u64 cells, int order, int round, u64 key, u32 part,
                           u32 step, u32 k0, u32 k1, const double *gas, int budget, u32 *turns,
                           const u32 *served, CARRIED *carried, CARRIED *next, u32 *counts,
                           u32 passed_before, u32 written_before) {
    u64 that_passed = (u32)(counts[PASSED] - passed_before);
    for (u64 t = 0; t < threads; t++) {
        if (t < carried_before)
            go_on_with(velocities, kinds, carried + t, served, step, k0, k1, gas, budget);
        else if (t - carried_before < that_passed)
            pair_for_a_while(velocities, kinds, starts, made, before,
                             (u64)passed[t - carried_before], cells, order, round, key, part, step,
                             k0, k1, gas, budget, turns, next, counts, written_before);
    }
}

void k_flow_carried(double *velocities, const unsigned char *kinds, u64 threads, u32 step, u32 k0,
                    u32 k1, const double *gas, int budget, const u32 *served, CARRIED *carried) {
    for (u64 t = 0; t < threads; t++)
        go_on_with(velocities, kinds, carried + t, served, step, k0, k1, gas, budget);
}

void k_flow_let_go(u64 threads, const CARRIED *carried, u32 *served, CARRIED *next, u32 *counts,
                   u32 written_before) {
    for (u64 t = 0; t < threads; t++) let_go_of(carried + t, served, next, counts, written_before);
}

double k_flow_kept(const double *kept, u64 cells, int column) {
    double sum = 0.0;
    for (u64 c = 0; c < cells; c++) sum += kept[KEPT * c + column];
    return sum;
}

/* How many particles differ between two gases, for counting the pairs
 * that passed the test. */
u64 k_flow_changed(const double *velocities, const double *before, u64 particles) {
    u64 changed = 0;
    for (u64 i = 0; i < particles; i++) {
        int differs = 0;
        for (int a = 0; a < OF_A_PARTICLE; a++)
            if (velocities[OF_A_PARTICLE * i + a] != before[OF_A_PARTICLE * i + a]) differs = 1;
        changed += differs;
    }
    return changed;
}

/* For the checks: the plan of one cell, the places of one pair, the
 * flight of one particle and one collision. */
u32 k_flow_plan_of_one(u64 n, const double *scheme, double *kept, u32 *made) {
    return plan_of_a_cell(n, 0, scheme, kept, made);
}

void k_flow_wanted(u64 n, const double *scheme, const double *kept, double *wanted) {
    int over;
    wanted_by_a_cell(n, 0, scheme, kept, wanted, &over);
}

void k_flow_members(int order, int round, u64 s, const u32 *made, u64 n, const u32 *keys,
                    u64 *two) {
    members_of_a_pair(order, round, s, made, n, bits_of_a_cell(n), keys, two, two + 1);
}

u64 k_flow_order(u64 place, u64 n, const u32 *keys) {
    return order_of(place, n, bits_of_a_cell(n), keys);
}

void k_flow_places(int order, int round, u64 s, const u32 *made, u64 *places) {
    places_of_a_pair(order, round, s, made, places, places + 1);
}

double k_flow_folded(double z, double height, int ends, double *along) {
    return folded(z, height, ends, along);
}

void k_flow_collide(double *velocities, const unsigned char *kinds, u64 pairs, u32 k0, u32 k1,
                    const double *gas) {
    for (u64 p = 0; p < pairs; p++)
        collide_in_a_gas(velocities, kinds, 2 * p, 2 * p + 1, (u32)p, 0, 7, 0, k0, k1, gas);
}

/* One collision followed along its path: the cosine and the sine of the
 * angle it turns by, and the steps it took. `force` is as behind the
 * numbers of a gas. */
void k_flow_path(double impact, double energy, double reach, double stride, int by_way,
                 const double *force, double *out) {
    int steps;
    turned_along_a_path(impact, energy, reach, stride, by_way, force, out, out + 1, &steps);
    out[2] = (double)steps;
}

#ifdef HDSMC_MOLECULES
void k_flow_pull_of_molecules(const double *places, u64 threads, const double *gas, double *out) {
    for (u64 t = 0; t < threads; t++) pull_for_the_checks(places, t, gas, out);
}

void k_flow_paths_of_molecules(double *states, const double *energies, u64 threads,
                               const double *gas, int budget, int *steps) {
    for (u64 t = 0; t < threads; t++) path_for_the_checks(states, energies, t, gas, budget, steps);
}

void k_flow_pairs_of_molecules(double *velocities, const unsigned char *kinds, u64 threads, u32 k0,
                               u32 k1, const double *gas, int *steps) {
    for (u64 t = 0; t < threads; t++) pair_for_the_checks(velocities, kinds, t, k0, k1, gas, steps);
}
#endif
