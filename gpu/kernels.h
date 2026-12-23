/* The collision kernels of the GPU experiment, as functions of one element.
 *
 * Every function here does the work of one thread of a graphics
 * processor: one pair of a round, one pair of Bird's scheme, one cell, one
 * particle. The same text is compiled twice. For a graphics processor it
 * is put in front of kernels_cuda.cu, whose kernels call one function for
 * each thread. For the processor of a laptop it is put in front of
 * cpu_backend.c, whose loops call the same functions one element after
 * another, so that the arithmetic can be checked where there is no
 * graphics processor.
 *
 * The gas is Maxwell molecules: every pair collides at the same rate, and
 * a collision gives the relative velocity a new direction, every
 * direction as likely. So no pair is turned down, and a collision is
 * its two particles and two random numbers.
 */

typedef unsigned int u32;
typedef unsigned long long u64;

#ifdef HDSMC_CUDA
#define DEV __device__ __forceinline__
#define ONE_COPY __device__ __noinline__
#define MULHI64(a, b) __umul64hi((a), (b))
#define ATOMIC_MIN_U32(p, v) atomicMin((unsigned int *)(p), (unsigned int)(v))
#else
#include <math.h>
#define DEV static inline
#define ONE_COPY static
#define MULHI64(a, b) ((u64)(((unsigned __int128)(a) * (unsigned __int128)(b)) >> 64))
#define ATOMIC_MIN_U32(p, v)                                                   \
    do {                                                                       \
        if (*(p) > (v)) *(p) = (v);                                            \
    } while (0)
#endif

/* The numbers of a particle: its velocity, and for a molecule that turns
 * its turning after it (below). The kernels are compiled for the one or
 * for the other, as they are for the force of a table. */
#ifdef HDSMC_MOLECULES
#define OF_A_PARTICLE 6
#else
#define OF_A_PARTICLE 3
#endif

/* No pair holds this particle. */
#define UNCLAIMED 0xFFFFFFFFu

/* What a random number is for: the third word of its counter. */
#define FOR_THE_START 0x53544152u
#define FOR_THE_PAIRS_OF_BIRD 0x44524157u
#define FOR_THE_COLLISIONS_OF_BIRD 0x42495244u

/* ---- Random numbers: Philox 4x32, ten rounds (Salmon et al., 2011). ----
 *
 * A random number is a function of a counter and a key and of nothing
 * else, so a thread needs no state, and a seed gives the same gas however
 * the work is shared out.
 */
DEV void philox(u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, u32 *out) {
    for (int round = 0; round < 10; round++) {
        u64 p0 = (u64)0xD2511F53u * c0;
        u64 p1 = (u64)0xCD9E8D57u * c2;
        u32 n0 = (u32)(p1 >> 32) ^ c1 ^ k0;
        u32 n1 = (u32)p1;
        u32 n2 = (u32)(p0 >> 32) ^ c3 ^ k1;
        u32 n3 = (u32)p0;
        c0 = n0;
        c1 = n1;
        c2 = n2;
        c3 = n3;
        k0 += 0x9E3779B9u;
        k1 += 0xBB67AE85u;
    }
    out[0] = c0;
    out[1] = c1;
    out[2] = c2;
    out[3] = c3;
}

/* A number uniform in [0, 1), of 53 random bits. */
DEV double uniform(u32 high, u32 low) {
    return (double)((((u64)high << 32) | low) >> 11) * (1.0 / 9007199254740992.0);
}

DEV u64 splitmix(u64 x) {
    x += 0x9E3779B97F4A7C15ull;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}

DEV u32 mix32(u32 x) {
    x ^= x >> 16;
    x *= 0x7FEB352Du;
    x ^= x >> 15;
    x *= 0x846CA68Bu;
    x ^= x >> 16;
    return x;
}

/* ---- A random order of the particles of a cell, with no sorting. ----
 *
 * The place `x` of the order holds the particle `order_of(x)`. It is a
 * Feistel network on the smallest power of two that holds the cell,
 * walked again while it lands outside the cell, which keeps it one to
 * one. Its halves may differ by a bit, so each round works on the half
 * that the round before left. The keys of the rounds are of the cell and
 * the step.
 *
 * The fewer the bits, the more rounds it takes for every pair and every
 * three of particles to be in given places as often as any other. The
 * checks found 24 rounds to be enough for a cell of 5, 12 for cells of 16
 * and of 30, 8 for a cell of 100 and 6 for cells of a thousand and more.
 */
#define MOST_ROUNDS 24

DEV int rounds_of_the_order(u32 bits) {
    return bits >= 16 ? 8 : (bits >= 8 ? 16 : MOST_ROUNDS);
}

DEV void keys_of_the_order(u64 key, u32 bits, u32 *keys) {
    int rounds = rounds_of_the_order(bits);
    for (int i = 0; i < rounds; i++) keys[i] = (u32)splitmix(key + (u64)i * 0xD6E8FEB86659FD93ull);
}

DEV u64 order_of(u64 x, u64 particles, u32 bits, const u32 *keys) {
    if (particles <= 1) return 0;
    int rounds = rounds_of_the_order(bits);
    u32 a = bits >> 1;
    u32 b = bits - a;
    u64 mask_a = ((u64)1 << a) - 1;
    u64 mask_b = ((u64)1 << b) - 1;
    do {
        u64 left = x >> b;
        u64 right = x & mask_b;
        for (int i = 0; i < rounds; i++) {
            u64 mask = (i & 1) ? mask_b : mask_a;
            u64 next = (left + mix32((u32)right ^ keys[i])) & mask;
            left = right;
            right = next;
        }
        x = (left << b) | right;
    } while (x >= particles);
    return x;
}

/* For the checks: the particles that three places hold in the order of
 * the key number `sample`, as one number. `how` is 0 for the three
 * particles, 1 for the first two, 2 for which sixty-fourth of the cell
 * each of the first two is in, and 3 for their lowest six bits. */
DEV u64 places_of_an_order(u64 sample, u64 particles, u32 bits, u64 p0, u64 p1, u64 p2, int how) {
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(splitmix(sample * 0x9E3779B97F4A7C15ull + 12345), bits, keys);
    u64 a = order_of(p0, particles, bits, keys);
    u64 b = order_of(p1, particles, bits, keys);
    if (how == 0) return (a * particles + b) * particles + order_of(p2, particles, bits, keys);
    if (how == 1) return a * particles + b;
    if (how == 2) return MULHI64(a << 6, ((u64)1 << 63) / particles * 2) * 64 + MULHI64(b << 6, ((u64)1 << 63) / particles * 2);
    return (a & 63) * 64 + (b & 63);
}

/* ---- The collision of two particles. ----
 *
 * The relative velocity keeps its length and takes a new direction, drawn
 * from the counter of the pair. `cost` is the dial of the experiment: at 1
 * the new direction is written down; above 1 the relative velocity is
 * turned to it in `cost` small turns, one after another, as a collision
 * that has to be followed along its path is. Both end at the same
 * direction.
 *
 * The gas is given as numbers (GAS of them). A pair collides at a rate
 * that goes as a power of its relative speed: the power 0 is Maxwell
 * molecules, 1 hard spheres, and what lies between the variable hard
 * spheres. The pairs of a step are counted for the rate of a pair at the
 * speed FASTEST, which is the bound, and a pair passes the test with the
 * chance of its own rate over that. A pair that is turned down keeps its
 * velocities.
 *
 * SOFTNESS is the exponent of the variable soft spheres: the cosine of the
 * angle by which the relative velocity is turned is 2 u^(1/softness) - 1
 * for u drawn evenly, so that 1 is a direction drawn evenly over the
 * sphere, and above 1 the small angles come more often.
 *
 * With two kinds of particles, `kinds` says which each is. MASSES are
 * their masses, and RATES the rates of the pairs of two of the first
 * kind, of one of each, and of two of the second, each over the largest
 * of the three, which the pairs of a step are counted for.
 *
 * WELL above nothing is a gas whose collisions are followed along their
 * path (below): the temperature of the gas at rest over the depth of the
 * well of the force between two atoms. REACH is how far the force
 * reaches and STRIDE the most an atom moves in one step of its path,
 * both in diameters of the atom, and PACE whether the steps of a path
 * are of one length of time (0) or of one length of way (1).
 *
 * FORCE is where the force between two atoms begins: nothing for that of
 * Lennard-Jones, and else a table (argon_force.py), which makes the
 * numbers of the gas as many more as it has. Under nothing, it is the
 * sites of a molecule that turns (molecule_force.py), for which the
 * kernels are compiled another way (below).
 */
#define GAS 15
#define COST 0
#define POWER 1
#define FASTEST 2
#define SOFTNESS 3
#define KINDS 4
#define MASSES 5
#define RATES 7
#define WELL 10
#define REACH 11
#define STRIDE 12
#define PACE 13
#define FORCE 14
#define FOR_THE_TEST 0x54455354u

/* ---- A collision followed along its path. ----
 *
 * Two atoms pull at each other from afar and push each other away from
 * near, by the force of Lennard-Jones: the energy of the two at the
 * distance r is 4 (r^-12 - r^-6), in units of the depth of its well and
 * of the diameter of the atom. It is cut off at the distance `reach` and
 * raised by what it is there, so that it ends at nothing with no jump.
 * Two atoms that would pass farther apart than `reach` do not feel each
 * other, so the atoms have a size, the circle of the radius `reach`, and
 * no pair that meets is left out: the cut is the gas, and not a guess
 * about it.
 *
 * The path of one atom as the other sees it lies in a plane. It comes in
 * from the distance `reach`, moving along x, and would pass the other at
 * the distance `impact` if there were no force; `energy` is that of the
 * motion of the two towards each other. The path is taken in steps of
 * time (velocity Verlet, which every code that follows molecules uses),
 * each short enough that the atom moves by no more than `stride` at the
 * greatest speed that its energy lets it have, until it is `reach` away
 * again. What comes back is the direction it then moves in, as the
 * cosine and the sine of the angle it was turned by, and the steps taken.
 *
 * A slow pair takes more steps than a fast one, and a pair that grazes
 * fewer than one that meets head on: the cost of a collision is not the
 * same for all, as it is not in any code that follows the path. A slow
 * pair takes ten times the steps of the mean, and the threads of a
 * graphics processor that make the pairs of a round are done when the
 * slowest is.
 *
 * So the path can be taken another way, `by_way`: in steps of one length
 * of way. Each step is as long in time as moves the atom by `stride` at
 * the speed it has, or as the force would move it by that from rest,
 * whichever is the shorter. A slow pair then takes no more steps than a
 * fast one, and only a pair that circles takes many. Steps of unequal
 * length do not keep the energy as steps of one length do, and a slow
 * pair could be caught for good; so after each step the speed along the
 * line between the two is set to what the energy leaves it. The speed
 * across that line is left as it is: the turning of the two about each
 * other, which velocity Verlet keeps to the last digit, is kept so still.
 *
 * A pair that circles is let go, in the direction it then has, after
 * `MOST_STEPS_OF_A_PATH` times the steps of a straight path through the
 * middle, and after an eighth of that by way.
 */
#define MOST_STEPS_OF_A_PATH 64

/* A path that can be left part-way and gone on with: where the atom is,
 * how it moves, the force on it, the steps taken so far, and whether it
 * has been begun. A graphics processor is done with the pairs of a round
 * when the slowest is, so a round may give each path so many steps and no
 * more, and the few that are not at their end by then are gone on with
 * while the next round is made (flow_kernels.h). */
typedef struct {
    double x, y, vx, vy, ax, ay;
    int n, begun;
} PATH;

/* Whether the force of a gas is a table. On a graphics processor the
 * kernels are compiled for the one or for the other (flow_backends.py):
 * the code of the table, left in and never used, made every round of the
 * force of Lennard-Jones 2% slower. */
#if !defined(HDSMC_CUDA)
#define FROM_A_TABLE(force) ((force)[0] > 0.0)
#elif defined(HDSMC_TABLE)
#define FROM_A_TABLE(force) 1
#else
#define FROM_A_TABLE(force) 0
#endif

/* The force of a table: how many pieces it has, the square of the distance
 * at which the first begins, one over how much of the square a piece
 * covers, and then for each piece the four numbers of a cubic, which is
 * the force over the distance. Two atoms nearer than the first piece are
 * given what it begins with. */
DEV double pull_of_the_table(const double *force, double r2) {
    double place = (r2 - force[1]) * force[2];
    if (place < 0.0) place = 0.0;
    int piece = (int)place, last = (int)force[0] - 1;
    if (piece > last) piece = last;
    double t = place - piece;
    const double *row = force + 3 + 4 * piece;
    return row[0] + t * (row[1] + t * (row[2] + t * row[3]));
}

DEV void start_of_a_path(double impact, double energy, double reach, const double *force,
                         PATH *path) {
    double edge = reach * reach;
    path->x = -sqrt(edge - impact * impact);
    path->y = impact;
    path->vx = sqrt(2.0 * energy);
    path->vy = 0.0;
    double i2 = 1.0 / edge, i6 = i2 * i2 * i2;
    double pull = FROM_A_TABLE(force) ? pull_of_the_table(force, edge) : 24.0 * (2.0 * i6 * i6 - i6) * i2;
    path->ax = pull * path->x;
    path->ay = pull * path->y;
    path->n = 0;
    path->begun = 1;
}

/* Goes on with a path for `budget` steps at the most, or to its end with
 * a budget under nothing. Returns whether it is at its end. */
DEV int follow_a_path(PATH *path, double energy, double reach, double stride, int by_way,
                      int budget) {
    double edge = reach * reach;
    double x = path->x, y = path->y, vx = path->vx, vy = path->vy;
    double ax = path->ax, ay = path->ay;
    double dt = stride / sqrt(2.0 * (energy + 1.0));
    int most = (int)((by_way ? MOST_STEPS_OF_A_PATH / 8 : MOST_STEPS_OF_A_PATH) * 2.0 * reach / stride);
    double i2 = 1.0 / edge, i6 = i2 * i2 * i2;
    /* What the energy of the force is raised by, to end at nothing. */
    double raised = -4.0 * (i6 * i6 - i6);
    double pull;
    int n = path->n;
    int until = budget < 0 || most - n < budget ? most : n + budget;
    int ended = 0;
    while (n < until) {
        n++;
        if (by_way) dt = stride / (sqrt(vx * vx + vy * vy) + sqrt(stride * sqrt(ax * ax + ay * ay)));
        vx += 0.5 * dt * ax;
        vy += 0.5 * dt * ay;
        x += dt * vx;
        y += dt * vy;
        double r2 = x * x + y * y;
        /* Past the reach there is no force, so no second half of the
         * push. */
        if (r2 >= edge) {
            ended = 1;
            break;
        }
        i2 = 1.0 / r2;
        i6 = i2 * i2 * i2;
        pull = 24.0 * (2.0 * i6 * i6 - i6) * i2;
        ax = pull * x;
        ay = pull * y;
        vx += 0.5 * dt * ax;
        vy += 0.5 * dt * ay;
        if (by_way) {
            double along = (x * vx + y * vy) * i2;
            double tx = vx - along * x, ty = vy - along * y;
            double left = 2.0 * (energy - 4.0 * (i6 * i6 - i6) - raised) - (tx * tx + ty * ty);
            if (left > 0.0) {
                double k = sqrt(left * i2);
                if (along < 0.0) k = -k;
                vx = tx + k * x;
                vy = ty + k * y;
            }
        }
    }
    path->x = x;
    path->y = y;
    path->vx = vx;
    path->vy = vy;
    path->ax = ax;
    path->ay = ay;
    path->n = n;
    return ended || n >= most;
}

/* The same for the force of a table, in steps of time alone. It is a loop
 * of its own, so that the force of Lennard-Jones costs what it did. */
DEV int follow_a_path_by_table(PATH *path, double energy, double reach, double stride,
                               const double *force, int budget) {
    double edge = reach * reach;
    double x = path->x, y = path->y, vx = path->vx, vy = path->vy;
    double ax = path->ax, ay = path->ay;
    double dt = stride / sqrt(2.0 * (energy + 1.0));
    int most = (int)(MOST_STEPS_OF_A_PATH * 2.0 * reach / stride);
    int n = path->n;
    int until = budget < 0 || most - n < budget ? most : n + budget;
    int ended = 0;
    while (n < until) {
        n++;
        vx += 0.5 * dt * ax;
        vy += 0.5 * dt * ay;
        x += dt * vx;
        y += dt * vy;
        double r2 = x * x + y * y;
        if (r2 >= edge) {
            ended = 1;
            break;
        }
        double pull = pull_of_the_table(force, r2);
        ax = pull * x;
        ay = pull * y;
        vx += 0.5 * dt * ax;
        vy += 0.5 * dt * ay;
    }
    path->x = x;
    path->y = y;
    path->vx = vx;
    path->vy = vy;
    path->ax = ax;
    path->ay = ay;
    path->n = n;
    return ended || n >= most;
}

DEV void turned_along_a_path(double impact, double energy, double reach, double stride,
                             int by_way, const double *force, double *cosine, double *sine,
                             int *steps) {
    PATH path;
    start_of_a_path(impact, energy, reach, force, &path);
    if (FROM_A_TABLE(force))
        follow_a_path_by_table(&path, energy, reach, stride, force, -1);
    else
        follow_a_path(&path, energy, reach, stride, by_way, -1);
    double speed = sqrt(path.vx * path.vx + path.vy * path.vy);
    *cosine = path.vx / speed;
    *sine = path.vy / speed;
    *steps = path.n;
}

/* The chance that a pair passes the test, and what the first particle
 * takes of the new relative velocity: the share of the second in the mass
 * of the two. */
DEV double chance_of_a_pair(const double *velocities, const unsigned char *kinds, u64 first,
                            u64 second, const double *gas, double *share) {
    const double *v = velocities + OF_A_PARTICLE * first;
    const double *w = velocities + OF_A_PARTICLE * second;
    double gx = v[0] - w[0], gy = v[1] - w[1], gz = v[2] - w[2];
    double speed = sqrt(gx * gx + gy * gy + gz * gz);
    double chance = 1.0;
    *share = 0.5;
    if (gas[KINDS] > 1.0) {
        int s = kinds[first], t = kinds[second];
        chance = gas[RATES + s + t];
        if (s != t) *share = gas[MASSES + t] / (gas[MASSES + s] + gas[MASSES + t]);
    }
    double power = gas[POWER];
    if (power != 0.0) {
        double ratio = speed / gas[FASTEST];
        chance *= power == 1.0 ? ratio : pow(ratio, power);
    }
    return chance;
}

/* Whether a pair passes the test: by its own counter, so that asking
 * twice gives one answer. Where a collision costs much, the pairs are
 * asked first and only those that pass are handed to the threads that
 * make them, so that none of those stands idle beside one that works. */
DEV int passes_the_test(const double *velocities, const unsigned char *kinds, u64 first,
                        u64 second, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1,
                        const double *gas) {
    double share;
    double chance = chance_of_a_pair(velocities, kinds, first, second, gas, &share);
    if (chance < 1.0) {
        u32 q[4];
        philox(c0, c1, c2 ^ FOR_THE_TEST, c3, k0, k1, q);
        if (uniform(q[0], q[1]) >= chance) return 0;
    }
    return 1;
}

#ifdef HDSMC_MOLECULES
/* ---- Two molecules that turn, followed along their path. ----
 *
 * A molecule here is a stiff rod (molecule_force.py): it has a place, the
 * direction of its axis and a turning, and its atoms keep their distances.
 * A particle of such a gas has six numbers. The three after its velocity
 * are its turning: the vector about which the axis turns, of such a length
 * that half its square is the energy of the turning, as half the square of
 * the velocity is the energy of the flight. The axis is at right angles to
 * it. Where on its round the axis is, a particle does not keep: between
 * two collisions a molecule turns many times, so at the start of a
 * collision the axis is put anywhere on its round, every place as likely.
 *
 * The force is that of sites on the axes. Each site of the one molecule
 * acts on each site of the other, by an energy of the distance R of the
 * two,
 *
 *     A exp(-alpha R) - f6(b R) C6 / R^6 - f8(b R) C8 / R^8 + q / R,
 *
 * with f_n(x) = 1 - exp(-x) (1 + x + ... + x^n / n!). The energies are in
 * kelvin and the lengths in angstrom. WELL is then the temperature of the
 * gas at rest in kelvin, and REACH and STRIDE are in angstrom.
 *
 * The energy of two molecules is the sum over the pairs of sites. Between
 * two distances of the centres it is faded to nothing, with no jump in it
 * or in the force, so that two molecules farther apart than REACH do not
 * feel each other and the energy that a pair comes in with is the energy
 * it leaves with.
 *
 * The numbers of the molecule begin at FORCE: under nothing its sites,
 * the kinds of site, how hard it is to turn over the reduced mass of two
 * molecules, the depth of the deepest well, the square of the distance
 * that the fading begins at, and one over what the square grows by until
 * REACH. Then the place of each site on the axis, the kind of each site,
 * and for each two kinds the six numbers A, alpha, b, C6, C8 and q.
 *
 * The path is that of the one centre as the other sees it, with the mass
 * of the two counted as one, and of the two axes. A step is a half push,
 * a flight, and a half push: the push changes the velocity and the two
 * turnings by the force and by its twist on each rod, and in the flight
 * the centre moves straight and each axis turns about its turning, as a
 * rod left alone does. Run backwards, such a step undoes itself, and the
 * turning of the whole pair about its centre is kept to the last digit
 * (molecule_checks.py). The energy is kept to the square of the step, so
 * what a pair leaves with is set to the energy it came in with: the
 * velocity and the two turnings are all stretched by one number, which is
 * one to within the error of the path.
 */
#define MOST_SITES 8
#define FOR_THE_PHASES 0x50484153u
#define FOR_THE_AXIS_OF_THE_FIRST 0x41584931u
#define FOR_THE_AXIS_OF_THE_SECOND 0x41584932u

#define SITES 0
#define KINDS_OF_SITE 1
#define INERTIA 2
#define DEEPEST 3
#define FADES_FROM 4
#define FADES_OVER 5
#define OF_THE_SITES 6
#define OF_A_PAIR_OF_SITES 6

/* The path of two molecules, which can be left part-way and gone on with:
 * where the one centre is as the other sees it and how it moves, the two
 * axes, how fast each turns and about what, the steps taken so far, and
 * whether it has been begun. The force is not kept: it is the same when
 * it is worked out again from where the two are. */
typedef struct {
    double r[3], v[3], a[3], b[3], wa[3], wb[3];
    int n, begun;
} PATH_OF_TWO;

/* f_n(x). Under one, the difference would lose its digits, so the terms
 * of the series after x^n / n! are added up instead: `last` is that term
 * and `sum` the terms up to it. */
DEV double damped(double x, double ex, double sum, double last, int n) {
    if (x >= 1.0) return 1.0 - ex * sum;
    double term = last, rest = 0.0;
    for (int k = n + 1; k <= n + 18; k++) {
        term *= x / k;
        rest += term;
    }
    return ex * rest;
}

/* The energy of two sites at the square of their distance, and what
 * pulls them: minus the slope of the energy over the distance. */
DEV double of_two_sites(const double *c, double r2, double *pull) {
    if (r2 < 1e-8) r2 = 1e-8;
    double i2 = 1.0 / r2, r = sqrt(r2), i1 = r * i2;
    double energy = 0.0, slope = 0.0;
    if (c[0] != 0.0) {
        double e = c[0] * exp(-c[1] * r);
        energy = e;
        slope = -c[1] * e;
    }
    if (c[3] != 0.0 || c[4] != 0.0) {
        double x = c[2] * r, ex = exp(-x);
        double x2 = x * x, x6 = x2 * x2 * x2;
        double last = x6 * (1.0 / 720.0);
        double sum = 1.0 + x * (1.0 + x * (0.5 + x * (1.0 / 6.0 + x * (1.0 / 24.0 + x * (1.0 / 120.0 + x * (1.0 / 720.0))))));
        double i6 = i2 * i2 * i2;
        if (c[3] != 0.0) {
            double f = damped(x, ex, sum, last, 6);
            double far = c[3] * i6;
            energy -= f * far;
            slope -= (c[2] * ex * last - 6.0 * f * i1) * far;
        }
        if (c[4] != 0.0) {
            double seventh = x6 * x * (1.0 / 5040.0);
            last = x6 * x2 * (1.0 / 40320.0);
            sum += seventh + last;
            double f = damped(x, ex, sum, last, 8);
            double far = c[4] * i6 * i2;
            energy -= f * far;
            slope -= (c[2] * ex * last - 8.0 * f * i1) * far;
        }
    }
    if (c[5] != 0.0) {
        double q = c[5] * i1;
        energy += q;
        slope -= q * i1;
    }
    *pull = -slope * i1;
    return energy;
}

/* The energy of two molecules: `r` is the centre of the first as the
 * second sees it, `a` and `b` are their axes, and `edge` the square of
 * the reach. `f` is what pushes the first, and `ga` and `gb` are, for
 * each molecule, the sum over its sites of what pushes a site times where
 * on the axis the site is: the twist on a rod is its axis crossed with
 * that. */
DEV double pull_of_two_molecules(const double *m, const double *r, const double *a,
                                 const double *b, double edge, double *f, double *ga, double *gb) {
    for (int k = 0; k < 3; k++) f[k] = ga[k] = gb[k] = 0.0;
    double apart = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    if (apart >= edge) return 0.0;
    int sites = (int)(-m[SITES]), kinds = (int)m[KINDS_OF_SITE];
    const double *at = m + OF_THE_SITES, *kind = at + sites, *rows = kind + sites;
    double energy = 0.0;
    for (int i = 0; i < sites; i++) {
        double d = at[i];
        double px = r[0] + d * a[0], py = r[1] + d * a[1], pz = r[2] + d * a[2];
        const double *row = rows + OF_A_PAIR_OF_SITES * kinds * (int)kind[i];
        double sx = 0.0, sy = 0.0, sz = 0.0;
        for (int j = 0; j < sites; j++) {
            double e = at[j];
            double x = px - e * b[0], y = py - e * b[1], z = pz - e * b[2];
            double pull;
            energy += of_two_sites(row + OF_A_PAIR_OF_SITES * (int)kind[j], x * x + y * y + z * z, &pull);
            x *= pull;
            y *= pull;
            z *= pull;
            sx += x;
            sy += y;
            sz += z;
            gb[0] -= e * x;
            gb[1] -= e * y;
            gb[2] -= e * z;
        }
        f[0] += sx;
        f[1] += sy;
        f[2] += sz;
        ga[0] += d * sx;
        ga[1] += d * sy;
        ga[2] += d * sz;
    }
    /* Faded to nothing at the reach: by a share that is one where the
     * fading begins and nothing at the reach, and level at both. */
    double u = (apart - m[FADES_FROM]) * m[FADES_OVER];
    if (u > 0.0) {
        double left = 1.0 - u * u * u * (10.0 - u * (15.0 - 6.0 * u));
        double slope = -60.0 * u * u * (1.0 - u) * (1.0 - u) * m[FADES_OVER];
        for (int k = 0; k < 3; k++) {
            f[k] = left * f[k] - energy * slope * r[k];
            ga[k] *= left;
            gb[k] *= left;
        }
        energy *= left;
    }
    return energy;
}

/* An axis turned about its turning for a time, as a rod left alone
 * turns. The two are at right angles. */
DEV void turned_about(double *a, const double *w, double dt) {
    double square = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    if (square == 0.0) return;
    double size = sqrt(square);
    double c = cos(size * dt), s = sin(size * dt) / size;
    double x = w[1] * a[2] - w[2] * a[1], y = w[2] * a[0] - w[0] * a[2], z = w[0] * a[1] - w[1] * a[0];
    a[0] = c * a[0] + s * x;
    a[1] = c * a[1] + s * y;
    a[2] = c * a[2] + s * z;
}

/* Goes on with the path of two molecules for `budget` steps at the most,
 * or to its end with a budget under nothing. Returns whether it is at its
 * end: the two are `reach` apart again, or have gone round each other for
 * as many steps as a path may take. `energy` is what the pair came in
 * with, which the length of a step is taken from: no part of the pair
 * then moves by more than `stride` in a step for the flight of the
 * centres.
 *
 * One copy of it is compiled, and the force is worked out in one place of
 * it, for the reason given at `followed_for_a_while`: a pair that is left
 * part-way is to end with the same bits as one that is not. So the second
 * half of a push is given at the top of the loop, after the force of the
 * place that the flight led to, and a path that is gone on with begins
 * with that force again and with no push owed. */
ONE_COPY int follow_two_molecules(PATH_OF_TWO *path, double energy, const double *gas, int budget) {
    const double *m = gas + FORCE;
    double reach = gas[REACH], edge = reach * reach, stride = gas[STRIDE];
    double lighter = 1.0 / m[INERTIA];
    double dt = stride / sqrt(2.0 * (energy + m[DEEPEST]));
    double half = 0.5 * dt;
    int most = (int)(MOST_STEPS_OF_A_PATH * 2.0 * reach / stride);
    int n = path->n;
    int until = budget < 0 || most - n < budget ? most : n + budget;
    int ended = 0, owed = 0;
    double r[3], v[3], a[3], b[3], wa[3], wb[3];
    for (int k = 0; k < 3; k++) {
        r[k] = path->r[k];
        v[k] = path->v[k];
        a[k] = path->a[k];
        b[k] = path->b[k];
        wa[k] = path->wa[k];
        wb[k] = path->wb[k];
    }
    for (;;) {
        double f[3], ga[3], gb[3], ta[3], tb[3];
        pull_of_two_molecules(m, r, a, b, edge, f, ga, gb);
        ta[0] = (a[1] * ga[2] - a[2] * ga[1]) * lighter;
        ta[1] = (a[2] * ga[0] - a[0] * ga[2]) * lighter;
        ta[2] = (a[0] * ga[1] - a[1] * ga[0]) * lighter;
        tb[0] = (b[1] * gb[2] - b[2] * gb[1]) * lighter;
        tb[1] = (b[2] * gb[0] - b[0] * gb[2]) * lighter;
        tb[2] = (b[0] * gb[1] - b[1] * gb[0]) * lighter;
        if (owed)
            for (int k = 0; k < 3; k++) {
                v[k] += half * f[k];
                wa[k] += half * ta[k];
                wb[k] += half * tb[k];
            }
        if (n >= until) break;
        n++;
        for (int k = 0; k < 3; k++) {
            v[k] += half * f[k];
            wa[k] += half * ta[k];
            wb[k] += half * tb[k];
            r[k] += dt * v[k];
        }
        turned_about(a, wa, dt);
        turned_about(b, wb, dt);
        /* Past the reach there is no force, so no second half of the
         * push. */
        if (r[0] * r[0] + r[1] * r[1] + r[2] * r[2] >= edge) {
            ended = 1;
            break;
        }
        owed = 1;
    }
    for (int k = 0; k < 3; k++) {
        path->r[k] = r[k];
        path->v[k] = v[k];
        path->a[k] = a[k];
        path->b[k] = b[k];
        path->wa[k] = wa[k];
        path->wb[k] = wb[k];
    }
    path->n = n;
    return ended || n >= most;
}

/* Two directions at right angles to a direction and to each other. */
DEV void beside(const double *g, double *one, double *other) {
    double x = fabs(g[0]), y = fabs(g[1]), z = fabs(g[2]);
    double h[3] = {0.0, 0.0, 0.0};
    if (x <= y && x <= z)
        h[0] = 1.0;
    else if (y <= z)
        h[1] = 1.0;
    else
        h[2] = 1.0;
    one[0] = g[1] * h[2] - g[2] * h[1];
    one[1] = g[2] * h[0] - g[0] * h[2];
    one[2] = g[0] * h[1] - g[1] * h[0];
    double size = sqrt(one[0] * one[0] + one[1] * one[1] + one[2] * one[2]);
    one[0] /= size;
    one[1] /= size;
    one[2] /= size;
    other[0] = g[1] * one[2] - g[2] * one[1];
    other[1] = g[2] * one[0] - g[0] * one[2];
    other[2] = g[0] * one[1] - g[1] * one[0];
}

/* The axis of a molecule at the start of a collision: anywhere on the
 * round at right angles to its turning, by `phase`. A molecule that does
 * not turn at all has no round, and its axis points anywhere, every
 * direction as likely, by a counter of its own. */
DEV void axis_at_the_start(const double *w, double phase, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0,
                           u32 k1, double *axis) {
    double square = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
    if (square == 0.0) {
        u32 q[4];
        philox(c0, c1, c2, c3, k0, k1, q);
        double cosine = 2.0 * uniform(q[0], q[1]) - 1.0;
        double sine = sqrt(1.0 - cosine * cosine);
        double angle = 6.283185307179586 * uniform(q[2], q[3]);
        axis[0] = cosine;
        axis[1] = sine * cos(angle);
        axis[2] = sine * sin(angle);
        return;
    }
    double size = sqrt(square);
    double unit[3] = {w[0] / size, w[1] / size, w[2] / size};
    double one[3], other[3];
    beside(unit, one, other);
    double c = cos(6.283185307179586 * phase), s = sin(6.283185307179586 * phase);
    for (int k = 0; k < 3; k++) axis[k] = c * one[k] + s * other[k];
}

/* Two molecules as they come within reach of each other. Every place in
 * the circle of the reach is as likely. `g` is the velocity of the first
 * as the second sees it, `v` and `w` are the six numbers of the two. */
DEV void start_of_two_molecules(const double *v, const double *w, const double *g, double speed,
                                const double *gas, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1,
                                PATH_OF_TWO *path) {
    const double *m = gas + FORCE;
    u32 r[4], q[4];
    philox(c0, c1, c2, c3, k0, k1, r);
    philox(c0, c1, c2 ^ FOR_THE_PHASES, c3, k0, k1, q);
    double reach = gas[REACH];
    double impact = reach * sqrt(uniform(r[0], r[1]));
    double angle = 6.283185307179586 * uniform(r[2], r[3]);
    double c = cos(angle), s = sin(angle);
    double unit[3] = {g[0] / speed, g[1] / speed, g[2] / speed};
    double one[3], other[3];
    beside(unit, one, other);
    double back = sqrt(reach * reach - impact * impact);
    /* The energy of the flight of the two towards each other is a quarter
     * of the square of their speed, and that of a turning half its
     * square, both in units of the temperature of the gas at rest. */
    double faster = sqrt(0.5 * gas[WELL]), turns = sqrt(gas[WELL] / m[INERTIA]);
    for (int k = 0; k < 3; k++) {
        path->r[k] = impact * (c * one[k] + s * other[k]) - back * unit[k];
        path->v[k] = faster * g[k];
        path->wa[k] = turns * v[3 + k];
        path->wb[k] = turns * w[3 + k];
    }
    axis_at_the_start(path->wa, uniform(q[0], q[1]), c0, c1, c2 ^ FOR_THE_AXIS_OF_THE_FIRST, c3, k0, k1, path->a);
    axis_at_the_start(path->wb, uniform(q[2], q[3]), c0, c1, c2 ^ FOR_THE_AXIS_OF_THE_SECOND, c3, k0, k1, path->b);
    path->n = 0;
    path->begun = 1;
}

/* The collision of two molecules that turn, with `budget` steps for the
 * path at the most; `collide_for_a_while` says what comes back. One copy
 * of it is compiled, as of `followed_for_a_while`. */
ONE_COPY int molecules_for_a_while(double *velocities, const unsigned char *kinds, u64 first,
                                   u64 second, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1,
                                   const double *gas, PATH_OF_TWO *path, int budget) {
    double *v = velocities + OF_A_PARTICLE * first;
    double *w = velocities + OF_A_PARTICLE * second;
    double g[3] = {v[0] - w[0], v[1] - w[1], v[2] - w[2]};
    double speed = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);

    double share;
    double chance = chance_of_a_pair(velocities, kinds, first, second, gas, &share);
    if (chance < 1.0) {
        u32 q[4];
        philox(c0, c1, c2 ^ FOR_THE_TEST, c3, k0, k1, q);
        if (uniform(q[0], q[1]) >= chance) return 1;
    }
    if (speed == 0.0) return 1;

    const double *m = gas + FORCE;
    double well = gas[WELL], inertia = m[INERTIA];
    /* What the pair comes in with, in kelvin: its flight and its two
     * turnings. */
    double energy = well * (0.25 * speed * speed + 0.5 * (v[3] * v[3] + v[4] * v[4] + v[5] * v[5]) +
                            0.5 * (w[3] * w[3] + w[4] * w[4] + w[5] * w[5]));
    if (!path->begun) start_of_two_molecules(v, w, g, speed, gas, c0, c1, c2, c3, k0, k1, path);
    if (!follow_two_molecules(path, energy, gas, budget)) return 0;

    /* What it leaves with is set to what it came in with. */
    const double *pv = path->v, *wa = path->wa, *wb = path->wb;
    double left = 0.5 * (pv[0] * pv[0] + pv[1] * pv[1] + pv[2] * pv[2]) +
                  0.5 * inertia * (wa[0] * wa[0] + wa[1] * wa[1] + wa[2] * wa[2] + wb[0] * wb[0] + wb[1] * wb[1] + wb[2] * wb[2]);
    if (!(left > 0.0)) return 1;
    double stretched = sqrt(energy / left);
    double slower = stretched * sqrt(2.0 / well), turns = stretched * sqrt(inertia / well);
    double mx = 0.5 * (v[0] + w[0]), my = 0.5 * (v[1] + w[1]), mz = 0.5 * (v[2] + w[2]);
    double hx = slower * pv[0], hy = slower * pv[1], hz = slower * pv[2];
    v[0] = mx + 0.5 * hx;
    v[1] = my + 0.5 * hy;
    v[2] = mz + 0.5 * hz;
    w[0] = mx - 0.5 * hx;
    w[1] = my - 0.5 * hy;
    w[2] = mz - 0.5 * hz;
    for (int k = 0; k < 3; k++) {
        v[3 + k] = turns * wa[k];
        w[3 + k] = turns * wb[k];
    }
    return 1;
}
#define PATH_OF_A_PAIR PATH_OF_TWO
#else
#define PATH_OF_A_PAIR PATH

/* The collision of two atoms that are followed along their path, with
 * `budget` steps for the path at the most; `collide_for_a_while` says
 * what comes back.
 *
 * It is written out here by itself, and compiled once: a graphics
 * processor's compiler joins a product and a sum into one rounding where
 * it sees fit, and does not see fit alike in every place that a function
 * is written into. A pair that is left part-way is gone on with by
 * another kernel than the one that began it, and is to end with the same
 * bits as if it had not been left. */
ONE_COPY int followed_for_a_while(double *velocities, const unsigned char *kinds, u64 first,
                                  u64 second, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1,
                                  const double *gas, PATH *path, int budget) {
    double *v = velocities + OF_A_PARTICLE * first;
    double *w = velocities + OF_A_PARTICLE * second;
    double gx = v[0] - w[0], gy = v[1] - w[1], gz = v[2] - w[2];
    double speed = sqrt(gx * gx + gy * gy + gz * gz);

    double share;
    double chance = chance_of_a_pair(velocities, kinds, first, second, gas, &share);
    if (chance < 1.0) {
        u32 q[4];
        philox(c0, c1, c2 ^ FOR_THE_TEST, c3, k0, k1, q);
        if (uniform(q[0], q[1]) >= chance) return 1;
    }
    if (speed == 0.0) return 1;

    u32 r[4];
    philox(c0, c1, c2, c3, k0, k1, r);
    /* Every place in the circle of the reach is as likely, and the
     * energy is that of the two towards each other, in units of the
     * depth of the well. */
    double energy = 0.25 * gas[WELL] * speed * speed;
    const double *force = gas + FORCE;
    if (!path->begun)
        start_of_a_path(gas[REACH] * sqrt(uniform(r[0], r[1])), energy, gas[REACH], force, path);
    if (FROM_A_TABLE(force)) {
        if (!follow_a_path_by_table(path, energy, gas[REACH], gas[STRIDE], force, budget)) return 0;
    } else if (!follow_a_path(path, energy, gas[REACH], gas[STRIDE], gas[PACE] != 0.0, budget)) {
        return 0;
    }
    double left = sqrt(path->vx * path->vx + path->vy * path->vy);
    double cosine = path->vx / left, sine = path->vy / left;

    /* Turned by that angle from where it points now. */
    double angle = 6.283185307179586 * uniform(r[2], r[3]);
    double c = cos(angle), s = sin(angle);
    double beside = sqrt(gy * gy + gz * gz);
    double nx, ny, nz;
    if (beside > 1e-12 * speed) {
        nx = (cosine * gx + sine * s * beside) / speed;
        ny = (cosine * gy + sine * (speed * gz * c - gx * gy * s) / beside) / speed;
        nz = (cosine * gz - sine * (speed * gy * c + gx * gz * s) / beside) / speed;
    } else {
        double along = gx < 0.0 ? -1.0 : 1.0;
        nx = cosine * along;
        ny = sine * c;
        nz = sine * s;
    }
    double hx = speed * nx, hy = speed * ny, hz = speed * nz;
    double other = 1.0 - share;
    double mx = other * v[0] + share * w[0], my = other * v[1] + share * w[1];
    double mz = other * v[2] + share * w[2];
    v[0] = mx + share * hx;
    v[1] = my + share * hy;
    v[2] = mz + share * hz;
    w[0] = mx - other * hx;
    w[1] = my - other * hy;
    w[2] = mz - other * hz;
    return 1;
}
#endif

/* A collision, with `budget` steps for its path at the most, or all it
 * needs with a budget under nothing. Returns whether the pair is done
 * with: turned down, or made. Where it is not, nothing of the gas has
 * been changed, and the call is made again with the same `path`, which
 * holds how far it came. The two particles are not to be changed by
 * another pair in between: the pair is put to the test again, and is to
 * pass again. */
DEV int collide_for_a_while(double *velocities, const unsigned char *kinds, u64 first, u64 second,
                            u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, const double *gas,
                            PATH_OF_A_PAIR *path, int budget) {
#ifdef HDSMC_MOLECULES
    /* A gas with a well is one of molecules that turn. */
    if (gas[WELL] > 0.0)
        return molecules_for_a_while(velocities, kinds, first, second, c0, c1, c2, c3, k0, k1, gas,
                                     path, budget);
#else
    if (gas[WELL] > 0.0 && gas[COST] <= 1.0)
        return followed_for_a_while(velocities, kinds, first, second, c0, c1, c2, c3, k0, k1, gas,
                                    path, budget);
#endif
    double *v = velocities + OF_A_PARTICLE * first;
    double *w = velocities + OF_A_PARTICLE * second;
    double gx = v[0] - w[0], gy = v[1] - w[1], gz = v[2] - w[2];
    double speed = sqrt(gx * gx + gy * gy + gz * gz);
    int cost = (int)gas[COST];

    double share;
    double chance = chance_of_a_pair(velocities, kinds, first, second, gas, &share);
    if (chance < 1.0) {
        u32 q[4];
        philox(c0, c1, c2 ^ FOR_THE_TEST, c3, k0, k1, q);
        if (uniform(q[0], q[1]) >= chance) return 1;
    }

    u32 r[4];
    philox(c0, c1, c2, c3, k0, k1, r);
    double softness = gas[SOFTNESS];
    double well = gas[WELL];
    double angle = 6.283185307179586 * uniform(r[2], r[3]);
    double nx, ny, nz;
    if (softness == 1.0 && well == 0.0) {
        double cosine = 2.0 * uniform(r[0], r[1]) - 1.0;
        double sine = sqrt(1.0 - cosine * cosine);
        nx = cosine;
        ny = sine * cos(angle);
        nz = sine * sin(angle);
    } else {
        /* Turned by an angle from where it points now. */
        double cosine, sine;
        if (well > 0.0) {
#ifndef HDSMC_MOLECULES
            /* Every place in the circle of the reach is as likely, and
             * the energy is that of the two towards each other, in units
             * of the depth of the well. */
            if (speed == 0.0) return 1;
            double energy = 0.25 * well * speed * speed;
            const double *force = gas + FORCE;
            if (!path->begun)
                start_of_a_path(gas[REACH] * sqrt(uniform(r[0], r[1])), energy, gas[REACH], force, path);
            if (FROM_A_TABLE(force)) {
                if (!follow_a_path_by_table(path, energy, gas[REACH], gas[STRIDE], force, budget))
                    return 0;
            } else if (!follow_a_path(path, energy, gas[REACH], gas[STRIDE], gas[PACE] != 0.0, budget)) {
                return 0;
            }
            double left = sqrt(path->vx * path->vx + path->vy * path->vy);
            cosine = path->vx / left;
            sine = path->vy / left;
#else
            return 1;
#endif
        } else {
            cosine = 2.0 * pow(uniform(r[0], r[1]), 1.0 / softness) - 1.0;
            sine = sqrt(1.0 - cosine * cosine);
        }
        double c = cos(angle), s = sin(angle);
        double beside = sqrt(gy * gy + gz * gz);
        if (beside > 1e-12 * speed) {
            nx = (cosine * gx + sine * s * beside) / speed;
            ny = (cosine * gy + sine * (speed * gz * c - gx * gy * s) / beside) / speed;
            nz = (cosine * gz - sine * (speed * gy * c + gx * gz * s) / beside) / speed;
        } else {
            double along = gx < 0.0 ? -1.0 : 1.0;
            nx = cosine * along;
            ny = sine * c;
            nz = sine * s;
        }
    }

    double hx = speed * nx, hy = speed * ny, hz = speed * nz;
    if (cost > 1 && speed > 0.0) {
        /* The axis of the turn, at right angles to both directions. */
        double ax = gy * nz - gz * ny, ay = gz * nx - gx * nz, az = gx * ny - gy * nx;
        double across = sqrt(ax * ax + ay * ay + az * az);
        double along = gx * nx + gy * ny + gz * nz;
        if (across > 1e-12 * speed) {
            ax /= across;
            ay /= across;
            az /= across;
            double turn = atan2(across, along) / cost;
            double c = cos(turn), s = sin(turn);
            double x = gx, y = gy, z = gz;
            for (int i = 0; i < cost; i++) {
                double tx = ay * z - az * y, ty = az * x - ax * z, tz = ax * y - ay * x;
                x = x * c + tx * s;
                y = y * c + ty * s;
                z = z * c + tz * s;
            }
            /* The small turns leave the length off by rounding: put it back. */
            double scale = speed / sqrt(x * x + y * y + z * z);
            hx = x * scale;
            hy = y * scale;
            hz = z * scale;
        }
    }

    if (share == 0.5) {
        double mx = 0.5 * (v[0] + w[0]), my = 0.5 * (v[1] + w[1]), mz = 0.5 * (v[2] + w[2]);
        v[0] = mx + 0.5 * hx;
        v[1] = my + 0.5 * hy;
        v[2] = mz + 0.5 * hz;
        w[0] = mx - 0.5 * hx;
        w[1] = my - 0.5 * hy;
        w[2] = mz - 0.5 * hz;
    } else {
        double other = 1.0 - share;
        double mx = other * v[0] + share * w[0], my = other * v[1] + share * w[1];
        double mz = other * v[2] + share * w[2];
        v[0] = mx + share * hx;
        v[1] = my + share * hy;
        v[2] = mz + share * hz;
        w[0] = mx - other * hx;
        w[1] = my - other * hy;
        w[2] = mz - other * hz;
    }
    return 1;
}

DEV void collide_in_a_gas(double *velocities, const unsigned char *kinds, u64 first, u64 second,
                          u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, const double *gas) {
    PATH_OF_A_PAIR path;
    path.begun = 0;
    collide_for_a_while(velocities, kinds, first, second, c0, c1, c2, c3, k0, k1, gas, &path, -1);
}

/* The collision of the first experiment: Maxwell molecules of one kind,
 * whose direction is drawn evenly. It is what collide_in_a_gas makes of
 * that gas, to the last digit (checks.py), and is written out again for
 * its speed: handed the numbers of the gas, the compiler for the card
 * leaves in each pair what other gases need, and a step of H-DSMC in one
 * cell of a billion particles then takes 80 ms and not 69. Bird's scheme,
 * whose time goes into sorting out its batches, takes the same either way. */
DEV void collide(double *velocities, u64 first, u64 second, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0,
                 u32 k1, int cost) {
    double *v = velocities + OF_A_PARTICLE * first;
    double *w = velocities + OF_A_PARTICLE * second;
    double gx = v[0] - w[0], gy = v[1] - w[1], gz = v[2] - w[2];
    double mx = 0.5 * (v[0] + w[0]), my = 0.5 * (v[1] + w[1]), mz = 0.5 * (v[2] + w[2]);
    double speed = sqrt(gx * gx + gy * gy + gz * gz);

    u32 r[4];
    philox(c0, c1, c2, c3, k0, k1, r);
    double cosine = 2.0 * uniform(r[0], r[1]) - 1.0;
    double sine = sqrt(1.0 - cosine * cosine);
    double angle = 6.283185307179586 * uniform(r[2], r[3]);
    double nx = cosine, ny = sine * cos(angle), nz = sine * sin(angle);

    double hx = speed * nx, hy = speed * ny, hz = speed * nz;
    if (cost > 1 && speed > 0.0) {
        /* The axis of the turn, at right angles to both directions. */
        double ax = gy * nz - gz * ny, ay = gz * nx - gx * nz, az = gx * ny - gy * nx;
        double across = sqrt(ax * ax + ay * ay + az * az);
        double along = gx * nx + gy * ny + gz * nz;
        if (across > 1e-12 * speed) {
            ax /= across;
            ay /= across;
            az /= across;
            double turn = atan2(across, along) / cost;
            double c = cos(turn), s = sin(turn);
            double x = gx, y = gy, z = gz;
            for (int i = 0; i < cost; i++) {
                double tx = ay * z - az * y, ty = az * x - ax * z, tz = ax * y - ay * x;
                x = x * c + tx * s;
                y = y * c + ty * s;
                z = z * c + tz * s;
            }
            /* The small turns leave the length off by rounding: put it back. */
            double scale = speed / sqrt(x * x + y * y + z * z);
            hx = x * scale;
            hy = y * scale;
            hz = z * scale;
        }
    }

    v[0] = mx + 0.5 * hx;
    v[1] = my + 0.5 * hy;
    v[2] = mz + 0.5 * hz;
    w[0] = mx - 0.5 * hx;
    w[1] = my - 0.5 * hy;
    w[2] = mz - 0.5 * hz;
}

/* ---- The start: two streams against each other, one colder. ----
 *
 * Half the particles move along x at the speed 1 with the temperature
 * 1.5, the other half against it with the temperature 0.5. The gas then
 * has a stress, which Maxwell molecules lose at half the collision rate,
 * and a heat flux, which they lose at a third of it.
 */
DEV void start_of(double *velocities, u64 particle, u32 k0, u32 k1) {
    u32 r[4], q[4];
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START, 0, k0, k1, r);
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START, 1, k0, k1, q);
    double sign = (q[3] & 1u) ? 1.0 : -1.0;
    double width = sqrt(sign > 0.0 ? 1.5 : 0.5);
    /* Two pairs of normal numbers, by Box and Muller. The first of the
     * four uniform numbers is kept above nothing for its logarithm. */
    double u1 = 1.0 - uniform(r[0], r[1]), u2 = uniform(r[2], r[3]);
    double u3 = 1.0 - uniform(q[0], q[1]), u4 = uniform(q[2], q[3] >> 1);
    double radius = sqrt(-2.0 * log(u1));
    double other = sqrt(-2.0 * log(u3));
    double *v = velocities + OF_A_PARTICLE * particle;
    v[0] = sign + width * radius * cos(6.283185307179586 * u2);
    v[1] = width * radius * sin(6.283185307179586 * u2);
    v[2] = width * other * cos(6.283185307179586 * u4);
}

/* ---- One pair of a round of H-DSMC (and of Nanbu's scheme, its first
 * order). ----
 *
 * The pairs of a round are laid out ahead of the step as runs of places
 * of the random order: the pair `j` of a run is the places `from_a + j`
 * and `from_b + j`. `starts` holds, for each run, the pairs before it.
 * Every cell takes the same runs, each with an order of its own. No place
 * is in two pairs of a round, so the pairs of a round can all be made at
 * once.
 */
DEV void pair_of_a_round(double *velocities, u64 thread, u64 pairs_per_cell, u64 particles_per_cell,
                         u32 bits, u64 key_of_the_order, int runs, const u64 *starts,
                         const u64 *from_a, const u64 *from_b, u32 k0, u32 k1, u32 step, u32 what,
                         int cost) {
    u64 cell = thread / pairs_per_cell;
    u64 pair = thread - cell * pairs_per_cell;
    int low = 0, high = runs - 1;
    while (low < high) {
        int middle = (low + high + 1) >> 1;
        if (starts[middle] <= pair)
            low = middle;
        else
            high = middle - 1;
    }
    u64 j = pair - starts[low];
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(splitmix(key_of_the_order ^ splitmix(cell)), bits, keys);
    u64 base = cell * particles_per_cell;
    u64 first = base + order_of(from_a[low] + j, particles_per_cell, bits, keys);
    u64 second = base + order_of(from_b[low] + j, particles_per_cell, bits, keys);
    collide(velocities, first, second, (u32)thread, (u32)(thread >> 32), what, step, k0, k1, cost);
}

/* ---- Bird's scheme. ----
 *
 * The pair `p` of a cell is two different particles of it, each pair as
 * likely, drawn from the counter of the pair. A later pair may hold a
 * particle of an earlier one, and is then to find it as the earlier pair
 * left it.
 */
DEV void pair_of_bird(u64 thread, u64 pairs_per_cell, u64 particles_per_cell, u32 k0, u32 k1,
                      u32 step, u32 *first, u32 *second) {
    u64 cell = thread / pairs_per_cell;
    u32 r[4];
    philox((u32)thread, (u32)(thread >> 32), FOR_THE_PAIRS_OF_BIRD, step, k0, k1, r);
    u64 i = MULHI64(((u64)r[0] << 32) | r[1], particles_per_cell);
    u64 j = MULHI64(((u64)r[2] << 32) | r[3], particles_per_cell - 1);
    if (j >= i) j++;
    *first = (u32)(cell * particles_per_cell + i);
    *second = (u32)(cell * particles_per_cell + j);
}

/* One cell, its pairs one after another: Bird's scheme as it is written,
 * and what one thread of a graphics processor does for one cell. */
DEV void cell_of_bird(double *velocities, u64 cell, u64 pairs_per_cell, u64 particles_per_cell,
                      u32 k0, u32 k1, u32 step, int cost) {
    for (u64 p = 0; p < pairs_per_cell; p++) {
        u64 thread = cell * pairs_per_cell + p;
        u32 first, second;
        pair_of_bird(thread, pairs_per_cell, particles_per_cell, k0, k1, step, &first, &second);
        collide(velocities, first, second, (u32)thread, (u32)(thread >> 32),
                FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, cost);
    }
}

/* Bird's scheme in batches, first half of a batch: a pair that is not yet
 * made writes its number to its two particles, and a particle keeps the
 * lowest. */
DEV void claim_of_a_pair(u64 pair, const u32 *first, const u32 *second, u32 *held_by) {
    ATOMIC_MIN_U32(held_by + first[pair], (u32)pair);
    ATOMIC_MIN_U32(held_by + second[pair], (u32)pair);
}

/* Second half: a pair that both its particles kept is the earliest pair
 * left that holds either, so it is made now, and lets its particles go.
 * Two pairs made in one batch hold no particle in common, and two that do
 * are made in the order they were drawn in: this is Bird's scheme and no
 * other. Returns whether the pair was made. */
DEV int make_if_held(double *velocities, u64 pair, const u32 *first, const u32 *second,
                     u32 *held_by, u32 k0, u32 k1, u32 step, int cost) {
    u32 a = first[pair], b = second[pair];
    if (held_by[a] != (u32)pair || held_by[b] != (u32)pair) return 0;
    collide(velocities, a, b, (u32)pair, (u32)(pair >> 32), FOR_THE_COLLISIONS_OF_BIRD, step, k0,
            k1, cost);
    held_by[a] = UNCLAIMED;
    held_by[b] = UNCLAIMED;
    return 1;
}

/* The same in two halves, for a collision that costs much. The threads of
 * a graphics processor go in step in groups of 32, so a thread whose pair
 * is not made waits for those beside it whose pairs are. So the pairs to
 * make are only marked here, and let go of their particles; they are then
 * gathered, and `collision_of_bird` makes them with no thread waiting. */
DEV int let_go_if_held(u64 pair, const u32 *first, const u32 *second, u32 *held_by) {
    u32 a = first[pair], b = second[pair];
    if (held_by[a] != (u32)pair || held_by[b] != (u32)pair) return 0;
    held_by[a] = UNCLAIMED;
    held_by[b] = UNCLAIMED;
    return 1;
}

DEV void collision_of_bird(double *velocities, u64 pair, const u32 *first, const u32 *second,
                           u32 k0, u32 k1, u32 step, int cost) {
    collide(velocities, first[pair], second[pair], (u32)pair, (u32)(pair >> 32),
            FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, cost);
}

/* ---- What is measured: the sums of one stretch of the particles. ----
 *
 * out[0..2] the velocity, out[3] vx^2, out[4] vy^2 + vz^2, out[5] vx v^2,
 * out[6] v^4, and the squares of the two things that are followed, for
 * their scatter: out[7] of vx^2 - (vy^2 + vz^2) / 2, out[8] of vx v^2 / 2.
 */
DEV void sums_of_a_stretch(const double *velocities, u64 from, u64 to, double *out) {
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0, s8 = 0;
    for (u64 i = from; i < to; i++) {
        const double *v = velocities + OF_A_PARTICLE * i;
        double xx = v[0] * v[0], rest = v[1] * v[1] + v[2] * v[2];
        s0 += v[0];
        s1 += v[1];
        s2 += v[2];
        s3 += xx;
        s4 += rest;
        s5 += v[0] * (xx + rest);
        s6 += (xx + rest) * (xx + rest);
        s7 += (xx - 0.5 * rest) * (xx - 0.5 * rest);
        s8 += 0.25 * v[0] * v[0] * (xx + rest) * (xx + rest);
    }
    out[0] = s0;
    out[1] = s1;
    out[2] = s2;
    out[3] = s3;
    out[4] = s4;
    out[5] = s5;
    out[6] = s6;
    out[7] = s7;
    out[8] = s8;
}
