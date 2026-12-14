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
 */
#define GAS 14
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

DEV void start_of_a_path(double impact, double energy, double reach, PATH *path) {
    double edge = reach * reach;
    path->x = -sqrt(edge - impact * impact);
    path->y = impact;
    path->vx = sqrt(2.0 * energy);
    path->vy = 0.0;
    double i2 = 1.0 / edge, i6 = i2 * i2 * i2;
    double pull = 24.0 * (2.0 * i6 * i6 - i6) * i2;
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

DEV void turned_along_a_path(double impact, double energy, double reach, double stride,
                             int by_way, double *cosine, double *sine, int *steps) {
    PATH path;
    start_of_a_path(impact, energy, reach, &path);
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
    const double *v = velocities + 3 * first;
    const double *w = velocities + 3 * second;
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
    double *v = velocities + 3 * first;
    double *w = velocities + 3 * second;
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
    if (!path->begun)
        start_of_a_path(gas[REACH] * sqrt(uniform(r[0], r[1])), energy, gas[REACH], path);
    if (!follow_a_path(path, energy, gas[REACH], gas[STRIDE], gas[PACE] != 0.0, budget)) return 0;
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

/* A collision, with `budget` steps for its path at the most, or all it
 * needs with a budget under nothing. Returns whether the pair is done
 * with: turned down, or made. Where it is not, nothing of the gas has
 * been changed, and the call is made again with the same `path`, which
 * holds how far it came. The two particles are not to be changed by
 * another pair in between: the pair is put to the test again, and is to
 * pass again. */
DEV int collide_for_a_while(double *velocities, const unsigned char *kinds, u64 first, u64 second,
                            u32 c0, u32 c1, u32 c2, u32 c3, u32 k0, u32 k1, const double *gas,
                            PATH *path, int budget) {
    if (gas[WELL] > 0.0 && gas[COST] <= 1.0)
        return followed_for_a_while(velocities, kinds, first, second, c0, c1, c2, c3, k0, k1, gas,
                                    path, budget);
    double *v = velocities + 3 * first;
    double *w = velocities + 3 * second;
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
            /* Every place in the circle of the reach is as likely, and
             * the energy is that of the two towards each other, in units
             * of the depth of the well. */
            if (speed == 0.0) return 1;
            double energy = 0.25 * well * speed * speed;
            if (!path->begun)
                start_of_a_path(gas[REACH] * sqrt(uniform(r[0], r[1])), energy, gas[REACH], path);
            if (!follow_a_path(path, energy, gas[REACH], gas[STRIDE], gas[PACE] != 0.0, budget))
                return 0;
            double left = sqrt(path->vx * path->vx + path->vy * path->vy);
            cosine = path->vx / left;
            sine = path->vy / left;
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
    PATH path;
    path.begun = 0;
    collide_for_a_while(velocities, kinds, first, second, c0, c1, c2, c3, k0, k1, gas, &path, -1);
}

/* The collision of the first experiment: Maxwell molecules of one kind,
 * whose direction is drawn evenly. */
DEV void collide(double *velocities, u64 first, u64 second, u32 c0, u32 c1, u32 c2, u32 c3, u32 k0,
                 u32 k1, int cost) {
    double gas[GAS] = {(double)cost, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    collide_in_a_gas(velocities, 0, first, second, c0, c1, c2, c3, k0, k1, gas);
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
    double *v = velocities + 3 * particle;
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
        const double *v = velocities + 3 * i;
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
