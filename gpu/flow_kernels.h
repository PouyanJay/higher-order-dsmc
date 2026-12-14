/* The kernels of a flow, as functions of one element. This text comes
 * after that of kernels.h, and is compiled twice as that is.
 *
 * The flows are those of the solver. Between two planes the gas moves
 * along x alone, in cells side by side. Between two cylinders a particle
 * has a radius and, where the flow is cut into layers along the axis, a
 * height; its velocity is along the radius, around the axis and along the
 * axis, and a cell is a ring. In both, `x` is the place across the gap
 * and `z` the height.
 *
 * The units are the solver's: the temperature and the number density are
 * one where the gas is at rest, a molecule collides once in a unit of
 * time there, and a length is a thermal speed times that.
 *
 * A step is flight and then collisions. In flight every particle moves and
 * meets the walls; the particles are then put side by side cell by cell;
 * and each cell makes its collisions, of a number that goes as the
 * particles it holds at that step.
 *
 * So that a card of thousands of threads has small cells to fill it, the
 * gas is so many copies of the flow side by side, which never meet: the
 * particles of a copy keep to their stretch of the arrays. That is how a
 * flow that changes in time is averaged, too.
 */

#ifdef HDSMC_CUDA
#define ADD_AT_ONCE(p, v) atomicAdd((p), (v))
#define NEXT_OF(p) atomicAdd((unsigned int *)(p), 1u)
#define BITS_OF(x) (64 - __clzll((unsigned long long)(x)))
#else
#define ADD_AT_ONCE(p, v) (*(p) += (v))
#define NEXT_OF(p) ((*(p))++)
#define BITS_OF(x) (64 - __builtin_clzll((unsigned long long)(x)))
#endif

#define FOR_THE_START_OF_A_FLOW 0x464C4F57u
#define FOR_THE_WALLS 0x57414C4Cu
#define FOR_WHAT_IS_OWED 0x4F574544u
#define FOR_THE_ROUNDS 0x524F554Eu

/* The numbers of a flow, as the kernels are given them. */
#define SHAPE 0
#define FROM 1
#define LENGTH 2
#define WIDTH 3
#define ACROSS 4
#define HEIGHT 5
#define ALONG 6
#define ENDS 7
#define PER_COPY 8
#define TIME_STEP 9
#define LOW_END 10
#define HIGH_END 11
#define LOW_SPEED 12
#define HIGH_SPEED 13
#define LOW_WIDTH 14
#define HIGH_WIDTH 15
#define PROFILE 16
#define AMPLITUDE 17
#define BEAM 18
#define SPEED_OF_THE_BEAM 19
#define KINDS_IN_THE_FLOW 20
#define WIDTHS 21
#define OF_THE_FIRST_KIND 23
#define DRIFTS 24

/* The shape of the gap. */
#define PLANES 0
#define CYLINDERS 1

/* A wall, or the ends of the axis. */
#define PERIODIC 0
#define DIFFUSE 1
#define SPECULAR 2

/* The gas at its start. */
#define AT_REST 0
#define SHEARED 1
#define A_WAVE 2
#define TWO_TEMPERATURES 3
#define A_SLOPE_OF_TEMPERATURE 4
#define TWO_KINDS_ADRIFT 5
#define TWO_KINDS_APART 6
#define TURNING 7
#define AS_GIVEN 8

/* The numbers of a scheme: which it is (0 for Bird's, else the order),
 * the collision fraction of a cell of the mean volume for each particle
 * that counts in it, the parts that a step is made in, and the shares of
 * the groups as polynomials of the collision fraction (four numbers for
 * each of the groups 1 to 3). Then how the particles of a cell are
 * counted for its number density: one fewer than it holds at the step, or
 * (AVERAGED, in steps) its mean over the steps before. And the rings
 * between two cylinders, which are not of one volume: how many lie across
 * the gap, where the first begins, how wide they are, and the radius of
 * the middle of the gap. PER_CELL is the particles of a cell of the mean
 * volume. */
#define SCHEME 0
#define FRACTION 1
#define PARTS 2
#define SHARES 3
#define AVERAGED 15
#define RINGS 16
#define FIRST_RING 17
#define WIDTH_OF_A_RING 18
#define MIDDLE_OF_THE_GAP 19
#define PER_CELL 20

/* What a cell keeps from step to step: what its rounds are owed, what is
 * counted of it, and the mean of the particles that it has held. */
#define KEPT 8
#define NOT_MADE 4
#define OVER_THE_LONGEST 5
#define MADE 6
#define AVERAGE 7
#define MOST_OWED 4.0

/* The sums of a row of the table of what is measured. */
#define MOMENTS 11

DEV u32 place_across(double x, const double *flow) {
    u32 cells = (u32)flow[ACROSS];
    double at = (x - flow[FROM]) / flow[WIDTH];
    u32 place = at > 0.0 ? (u32)at : 0;
    return place < cells ? place : cells - 1;
}

DEV u32 place_along(double z, const double *flow) {
    u32 cells = (u32)flow[ALONG];
    double at = z / flow[HEIGHT] * (double)cells;
    u32 place = at > 0.0 ? (u32)at : 0;
    return place < cells ? place : cells - 1;
}

/* The place of a particle in its copy of the flow: its cell there. */
DEV u32 place_in_a_copy(const double *x, const double *z, u64 particle, const double *flow) {
    u32 across = place_across(x[particle], flow);
    if (flow[ALONG] > 1.0) return place_along(z[particle], flow) * (u32)flow[ACROSS] + across;
    return across;
}

DEV u32 cell_at(const double *x, const double *z, u64 particle, const double *flow) {
    u32 of_a_copy = (u32)flow[ACROSS] * (u32)flow[ALONG];
    return (u32)(particle / (u64)flow[PER_COPY]) * of_a_copy + place_in_a_copy(x, z, particle, flow);
}

/* Two normal numbers from four random words, by Box and Muller. */
DEV void two_normal(u32 a, u32 b, u32 c, u32 d, double *first, double *second) {
    double radius = sqrt(-2.0 * log(1.0 - uniform(a, b)));
    double angle = 6.283185307179586 * uniform(c, d);
    *first = radius * cos(angle);
    *second = radius * sin(angle);
}

/* ---- The start. ----
 *
 * The particles of every copy anywhere in the gap, at the temperature
 * one, with the flow that the profile names. Of two kinds, the first
 * particles of a copy are of the first kind, and a kind has the thermal
 * speed of its mass.
 *
 * TWO_KINDS_ADRIFT is for a gas that does not fly: every cell holds the
 * same number of particles and the same of each kind, and each kind
 * drifts along x at a speed of its own. TWO_KINDS_APART has the first
 * kind in the lower half of the gap and the second in the upper.
 *
 * AS_GIVEN is the start of the flows between two cylinders: `given` holds,
 * for each ring across the gap, the share of the particles in the rings
 * up to it, the velocity of the gas around the axis and its thermal
 * speed, as the equations of a gas give them.
 */
DEV void start_of_a_flow(double *x, double *z, unsigned char *kinds, double *velocities,
                         u64 particle, const double *flow, const double *given, u32 k0, u32 k1) {
    u32 r[4], q[4], p[4];
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 0, k0, k1, r);
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 1, k0, k1, q);
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 2, k0, k1, p);
    int profile = (int)flow[PROFILE];
    int cylinders = (int)flow[SHAPE] == CYLINDERS;
    double length = flow[LENGTH], from = flow[FROM];
    u64 per_copy = (u64)flow[PER_COPY];
    u64 in_the_copy = particle % per_copy;

    int kind = 0;
    double width = 1.0;
    if (flow[KINDS_IN_THE_FLOW] > 1.0) {
        u64 of_a_cell = per_copy;
        u64 at = in_the_copy;
        if (profile == TWO_KINDS_ADRIFT) {
            of_a_cell = per_copy / (u64)flow[ACROSS];
            at = in_the_copy % of_a_cell;
        }
        u64 of_the_first = (u64)(flow[OF_THE_FIRST_KIND] * (double)of_a_cell + 0.5);
        kind = at < of_the_first ? 0 : 1;
        kinds[particle] = (unsigned char)kind;
        width = flow[WIDTHS + kind];
    }

    double u = uniform(p[0], p[1]);
    double at;
    if (profile == TWO_KINDS_ADRIFT) {
        u64 of_a_cell = per_copy / (u64)flow[ACROSS];
        at = from + ((double)(in_the_copy / of_a_cell) + u) * flow[WIDTH];
    } else if (profile == TWO_KINDS_APART) {
        at = from + 0.5 * length * (u + (double)kind);
    } else if (profile == AS_GIVEN) {
        u32 rings = (u32)flow[ACROSS], low = 0, high = rings - 1;
        while (low < high) {
            u32 middle = (low + high) / 2;
            if (given[3 * middle] <= u)
                low = middle + 1;
            else
                high = middle;
        }
        double a = from + low * flow[WIDTH], b = a + flow[WIDTH];
        at = sqrt(a * a + (b * b - a * a) * uniform(p[2], p[3]));
        width = given[3 * low + 2];
    } else if (cylinders) {
        double outer = from + length;
        at = sqrt(from * from + (outer * outer - from * from) * u);
    } else {
        at = from + length * u;
    }
    if (at >= from + length) at = cylinders ? from + length : from;
    if (at < from) at = from;

    double *v = velocities + 3 * particle;
    double spare;
    two_normal(r[0], r[1], r[2], r[3], v, v + 1);
    two_normal(q[0], q[1], q[2], q[3], v + 2, &spare);
    if (width != 1.0) {
        v[0] *= width;
        v[1] *= width;
        v[2] *= width;
    }
    double across = (at - from) / length;
    if (profile == SHEARED) v[1] += flow[AMPLITUDE] * (across - 0.5);
    if (profile == A_WAVE) v[1] += flow[AMPLITUDE] * sin(6.283185307179586 * across);
    if (profile == TWO_TEMPERATURES) {
        /* Hotter along x, and the temperature one: the gas then has a
         * stress and no flow, and its collisions are seen alone. */
        v[0] *= sqrt(1.5);
        v[1] *= sqrt(0.75);
        v[2] *= sqrt(0.75);
    }
    if (profile == A_SLOPE_OF_TEMPERATURE) {
        double low = flow[LOW_WIDTH] * flow[LOW_WIDTH], high = flow[HIGH_WIDTH] * flow[HIGH_WIDTH];
        double warmth = sqrt(low + (high - low) * across);
        v[0] *= warmth;
        v[1] *= warmth;
        v[2] *= warmth;
    }
    if (profile == TWO_KINDS_ADRIFT) v[0] += flow[DRIFTS + kind];
    if (profile == TURNING) v[1] += flow[AMPLITUDE] * at;
    if (profile == AS_GIVEN) v[1] += given[3 * place_across(at, flow) + 1];
    x[particle] = at;
    if (flow[ALONG] > 1.0) {
        u32 h[4];
        philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 3, k0, k1, h);
        double up = flow[HEIGHT] * uniform(h[0], h[1]);
        z[particle] = up < flow[HEIGHT] ? up : 0.0;
    }
}

/* ---- A wall that sends a particle back. ----
 *
 * As the solver sends it: into the gas with the speed of a gas at the
 * temperature of the wall that crosses a plane, along the wall with the
 * velocity of the wall and the scatter of that temperature. `into` is 1
 * where the gas lies above the wall and -1 where it lies below.
 *
 * The low wall of a gap between planes may send a share of the particles
 * that meet it as a beam instead: straight into the gas at one speed, with
 * next to no velocity along the wall. `sent` counts them. */
DEV void sent_back(double *v, int high, double into, int kind, u64 particle, u32 hits,
                   const double *flow, u32 step, u32 k0, u32 k1, u32 *sent) {
    u32 r[4], q[4];
    philox((u32)particle, 2 * hits, FOR_THE_WALLS, step, k0, k1, r);
    philox((u32)particle, 2 * hits + 1, FOR_THE_WALLS, step, k0, k1, q);
    double width = flow[high ? HIGH_WIDTH : LOW_WIDTH];
    if (flow[KINDS_IN_THE_FLOW] > 1.0) width *= flow[WIDTHS + kind];
    double along, across;
    two_normal(r[0], r[1], r[2], r[3], &along, &across);
    if (!high && flow[BEAM] > 0.0 && uniform(q[2], q[3]) < flow[BEAM]) {
        v[0] = flow[SPEED_OF_THE_BEAM];
        v[1] = 1e-6 * along;
        v[2] = 1e-6 * across;
        ADD_AT_ONCE(sent, 1u);
        return;
    }
    v[0] = into * width * sqrt(-2.0 * log(1.0 - uniform(q[0], q[1])));
    v[1] = flow[high ? HIGH_SPEED : LOW_SPEED] + width * along;
    v[2] = width * across;
}

/* ---- Flight between two planes: one particle for a time step. ----
 *
 * At a diffuse end the particle is sent back, and flies on for what is
 * left of the step. At a specular end it is turned back. */
DEV void flight_between_planes(double *x, double *velocities, int kind, u64 particle,
                               const double *flow, double time_step, u32 step, u32 k0, u32 k1,
                               u32 *sent) {
    double length = flow[LENGTH];
    double *v = velocities + 3 * particle;
    double at = x[particle];
    if ((int)flow[LOW_END] == PERIODIC) {
        double to = at + v[0] * time_step;
        at = to - length * floor(to / length);
        if (at < 0.0) at += length;
        if (at >= length) at = 0.0;
    } else {
        double left = time_step;
        u32 hits = 0;
        for (;;) {
            double to = at + v[0] * left;
            int high;
            if (to < 0.0) {
                left += at / v[0];
                at = 0.0;
                high = 0;
            } else if (to > length) {
                left -= (length - at) / v[0];
                at = length;
                high = 1;
            } else {
                at = to;
                break;
            }
            if (left < 0.0) left = 0.0;
            if ((int)flow[high ? HIGH_END : LOW_END] == SPECULAR)
                v[0] = -v[0];
            else
                sent_back(v, high, high ? -1.0 : 1.0, kind, particle, hits, flow, step, k0, k1, sent);
            hits++;
        }
    }
    x[particle] = at;
}

/* A height brought back between the ends of the axis, which are periodic
 * or two mirrors; a mirror turns the velocity along the axis. */
DEV double folded(double z, double height, int ends, double *along) {
    if (z >= 0.0 && z <= height) return z;
    if (ends == PERIODIC) {
        double w = z - height * floor(z / height);
        return (w >= 0.0 && w < height) ? w : 0.0;
    }
    double w = z - 2.0 * height * floor(z / (2.0 * height));
    if (w > height) {
        *along = -*along;
        w = 2.0 * height - w;
    }
    return w < 0.0 ? 0.0 : (w > height ? height : w);
}

/* ---- Flight between two cylinders. ----
 *
 * A particle flies in a straight line, which in these coordinates is a
 * curve. Put at (r, 0) with the velocity (along the radius, around the
 * axis), it is at (r + v_r t, v_theta t) after the time t: its new radius
 * is the length of that, its velocity is turned to the new radius, and
 * its angular momentum about the axis is kept. It meets a cylinder of the
 * radius R where (v_r^2 + v_theta^2) t^2 + 2 r v_r t + r^2 - R^2 = 0. An
 * inner radius of nothing is a cylinder filled to its axis. */
DEV void flight_between_cylinders(double *x, double *z, double *velocities, int kind, u64 particle,
                                  const double *flow, double time_step, u32 step, u32 k0, u32 k1,
                                  u32 *sent) {
    double inner = flow[FROM], outer = inner + flow[LENGTH];
    double *v = velocities + 3 * particle;
    double r = x[particle];
    int layers = flow[ALONG] > 1.0;
    double h = layers ? z[particle] : 0.0;
    double left = time_step;
    for (u32 hits = 0; hits < 64; hits++) {
        double planar = v[0] * v[0] + v[1] * v[1];
        double flight = left;
        int side = -1;
        if (planar > 0.0) {
            double t = -1.0;
            if (inner > 0.0 && v[0] < 0.0) {
                double under = r * r * v[0] * v[0] - planar * (r * r - inner * inner);
                if (under >= 0.0) {
                    t = (-r * v[0] - sqrt(under)) / planar;
                    side = 0;
                }
            }
            if (side < 0) {
                double under = r * r * v[0] * v[0] + planar * (outer * outer - r * r);
                t = (-r * v[0] + sqrt(under > 0.0 ? under : 0.0)) / planar;
                side = 1;
            }
            if (t < 0.0) t = 0.0;
            if (t < left)
                flight = t;
            else
                side = -1;
        }
        double px = r + v[0] * flight, py = v[1] * flight;
        if (layers) h = folded(h + v[2] * flight, flow[HEIGHT], (int)flow[ENDS], v + 2);
        if (side < 0) {
            double reached = sqrt(px * px + py * py);
            if (reached > 0.0) {
                double along = v[0], around = v[1];
                v[0] = (along * px + around * py) / reached;
                v[1] = r * around / reached;
            }
            r = reached < inner ? inner : (reached > outer ? outer : reached);
            break;
        }
        double wall = side ? outer : inner;
        double came = (v[0] * px + v[1] * py) / wall;
        double around = r * v[1] / wall;
        r = wall;
        if ((int)flow[side ? HIGH_END : LOW_END] == SPECULAR) {
            v[0] = -came;
            v[1] = around;
            if (came == 0.0) break;
        } else {
            sent_back(v, side, side ? -1.0 : 1.0, kind, particle, hits, flow, step, k0, k1, sent);
        }
        left -= flight;
    }
    x[particle] = r;
    if (layers) z[particle] = h;
}

/* Flight for a time step, and the cell that the particle ends in. */
DEV u32 moved(double *x, double *z, const unsigned char *kinds, double *velocities, u64 particle,
              const double *flow, double time_step, u32 step, u32 k0, u32 k1, u32 *sent) {
    int kind = flow[KINDS_IN_THE_FLOW] > 1.0 ? kinds[particle] : 0;
    if ((int)flow[SHAPE] == CYLINDERS)
        flight_between_cylinders(x, z, velocities, kind, particle, flow, time_step, step, k0, k1,
                                 sent);
    else
        flight_between_planes(x, velocities, kind, particle, flow, time_step, step, k0, k1, sent);
    return cell_at(x, z, particle, flow);
}

/* ---- What is measured: the sums of the rows of a table. ----
 *
 * A particle adds to the row of its place in its copy of the flow, and of
 * its kind where there are two: the row of a place holds the kinds one
 * after the other. A row is, in turn: the particles; their velocity; the
 * squares of its first component, and of the two others together; the
 * product of its first two components; and its first component times the
 * square of the whole.
 *
 * The three sums after those are, between two planes: the particles that
 * are of the beam, which are those with the speed of the beam to the last
 * bit; the cosine of pi times the place of the particle counted in
 * particles of its copy, from nothing at the low end to one at the high,
 * for two gases that mix; and nothing. Between two cylinders: the angular
 * momentum of a unit of mass, r v_theta; r v_r v_theta, which is what
 * carries it across the gap; and r^2.
 *
 * The particles of a cell are side by side, so a thread adds to a row
 * once and seldom more. */
DEV void sums_of_the_rows(const double *x, const double *z, const unsigned char *kinds,
                          const double *velocities, const u32 *starts, u64 from, u64 to,
                          const double *flow, double *table) {
    u32 now = 0xFFFFFFFFu;
    double s[MOMENTS];
    for (int m = 0; m < MOMENTS; m++) s[m] = 0.0;
    int two = flow[KINDS_IN_THE_FLOW] > 1.0;
    int cylinders = (int)flow[SHAPE] == CYLINDERS;
    int beam = flow[BEAM] > 0.0;
    u64 per_copy = (u64)flow[PER_COPY];
    u32 of_a_copy = (u32)flow[ACROSS] * (u32)flow[ALONG];
    for (u64 i = from; i < to; i++) {
        u32 place = place_in_a_copy(x, z, i, flow);
        u32 row = two ? 2 * place + kinds[i] : place;
        if (row != now) {
            if (now != 0xFFFFFFFFu)
                for (int m = 0; m < MOMENTS; m++) ADD_AT_ONCE(table + MOMENTS * now + m, s[m]);
            for (int m = 0; m < MOMENTS; m++) s[m] = 0.0;
            now = row;
        }
        const double *v = velocities + 3 * i;
        double rest = v[1] * v[1] + v[2] * v[2];
        s[0] += 1.0;
        s[1] += v[0];
        s[2] += v[1];
        s[3] += v[2];
        s[4] += v[0] * v[0];
        s[5] += rest;
        s[6] += v[0] * v[1];
        s[7] += v[0] * (v[0] * v[0] + rest);
        if (cylinders) {
            s[8] += x[i] * v[1];
            s[9] += x[i] * v[0] * v[1];
            s[10] += x[i] * x[i];
        } else {
            if (beam && v[0] == flow[SPEED_OF_THE_BEAM]) s[8] += 1.0;
            if (two) {
                u64 copy = i / per_copy;
                u64 cell = copy * of_a_copy + place;
                double within = (x[i] - flow[FROM]) / flow[WIDTH] - (double)place;
                double before = (double)(starts[cell] - copy * per_copy) +
                                within * (double)(starts[cell + 1] - starts[cell]);
                s[9] += cos(3.141592653589793 * before / (double)per_copy);
            }
        }
    }
    if (now != 0xFFFFFFFFu)
        for (int m = 0; m < MOMENTS; m++) ADD_AT_ONCE(table + MOMENTS * now + m, s[m]);
}

/* The sum of the first component of the velocity in every cell of every
 * copy, for the rings of vortices between two cylinders, which do not
 * turn the same way in every copy. */
DEV void first_component_in_the_cells(const double *x, const double *z, const double *velocities,
                                      u64 from, u64 to, const double *flow, double *of_the_cells) {
    u32 now = 0xFFFFFFFFu;
    double sum = 0.0;
    for (u64 i = from; i < to; i++) {
        u32 cell = cell_at(x, z, i, flow);
        if (cell != now) {
            if (now != 0xFFFFFFFFu) ADD_AT_ONCE(of_the_cells + now, sum);
            sum = 0.0;
            now = cell;
        }
        sum += velocities[3 * i];
    }
    if (now != 0xFFFFFFFFu) ADD_AT_ONCE(of_the_cells + now, sum);
}

/* ---- The collisions of a cell. ----
 *
 * A cell of `n` particles has the collision fraction of its own number
 * density, which the solver takes from one particle fewer than it holds,
 * so that its pairs go as n (n - 1).
 *
 * `wanted` is what the cell is to make in one part of a step, as real
 * numbers. For Bird's scheme it is its pairs. For H-DSMC it is, by
 * Eq. (29) of the article: the collisions of the first round; those of the
 * second (for the third order, in families of two, since a third round
 * comes after); and for the third round the pairs of the groups 0 and 2
 * and those of two particles of the group 1.
 */
/* The volume of a cell of the mean volume over that of the cell: one
 * between two planes, and between two cylinders the radius of the middle
 * of the gap over that of the middle of the ring. */
DEV double room_of_a_cell(u64 cell, const double *scheme) {
    u64 rings = (u64)scheme[RINGS];
    if (rings == 0) return 1.0;
    double middle = scheme[FIRST_RING] + ((double)(cell % rings) + 0.5) * scheme[WIDTH_OF_A_RING];
    return scheme[MIDDLE_OF_THE_GAP] / middle;
}

DEV void wanted_by_a_cell(u64 n, u64 cell, const double *scheme, const double *kept, double *wanted,
                          int *over) {
    for (int k = 0; k < 4; k++) wanted[k] = 0.0;
    *over = 0;
    if (n < 2) return;
    int order = (int)scheme[SCHEME];
    double counted = scheme[AVERAGED] > 0.0 ? kept[AVERAGE] : (double)(n - 1);
    double zeta = scheme[FRACTION] * room_of_a_cell(cell, scheme) * counted / scheme[PARTS];
    if (order == 0) {
        wanted[0] = 0.5 * (double)n * zeta;
        return;
    }
    if (zeta > 2.0 / (order + 1) * (1.0 + 1e-12)) *over = 1;
    double share[4] = {0.0, 0.0, 0.0, 0.0};
    double power = 1.0;
    for (int j = 1; j <= order; j++) {
        const double *c = scheme + SHARES + 4 * (j - 1);
        power *= zeta;
        double a = power * (c[0] + zeta * (c[1] + zeta * (c[2] + zeta * c[3])));
        share[j] = a > 0.0 ? a : 0.0;
    }
    double third = 0.5 * (double)n * share[3];
    double second = 0.5 * ((double)n * share[2] + 2.0 / 3.0 * third);
    wanted[0] = 0.5 * ((double)n * share[1] + 2.0 / 3.0 * third + second);
    if (order == 2) wanted[1] = second;
    if (order == 3) {
        wanted[1] = 0.5 * second;
        wanted[2] = 2.0 / 3.0 * third;
        wanted[3] = third / 3.0;
    }
}

/* What the cell makes of it in whole numbers. What a round is owed is
 * carried in `kept` to the next step of the cell, so that over its steps
 * the cell makes what it is to, and no more of it than MOST_OWED: what is
 * over that was never made, and is counted.
 *
 * `made` is then the pairs of the first round, the pairs of the second,
 * the pairs of the groups 0 and 2 in the third, and the pairs of the
 * third. Returns the collisions of the part. */
DEV u32 plan_of_a_cell(u64 n, u64 cell, const double *scheme, double *kept, u32 *made) {
    double w[4];
    int over;
    wanted_by_a_cell(n, cell, scheme, kept, w, &over);
    if (scheme[AVERAGED] > 0.0)
        kept[AVERAGE] += ((double)n - kept[AVERAGE]) / (scheme[AVERAGED] * scheme[PARTS]);
    int order = (int)scheme[SCHEME];
    for (int k = 0; k < 4; k++) w[k] += kept[k];
    u64 m[4] = {0, 0, 0, 0};
    u64 whole[4];
    for (int k = 0; k < 4; k++) whole[k] = w[k] > 0.0 ? (u64)w[k] : 0;
    double each[4] = {1.0, 1.0, 1.0, 1.0};
    if (n >= 2) {
        if (order == 0) {
            m[0] = whole[0];
        } else {
            m[0] = whole[0] < n / 2 ? whole[0] : n / 2;
            u64 fresh = n - 2 * m[0];
            if (order == 2) {
                u64 most = 2 * m[0] < fresh ? 2 * m[0] : fresh;
                m[1] = whole[1] < most ? whole[1] : most;
            }
            if (order == 3) {
                each[1] = 2.0;
                u64 most = m[0] < fresh / 2 ? m[0] : fresh / 2;
                m[1] = whole[1] < most ? whole[1] : most;
                fresh -= 2 * m[1];
                most = 4 * m[1] < fresh ? 4 * m[1] : fresh;
                m[2] = whole[2] < most ? whole[2] : most;
                most = 2 * ((m[0] - m[1]) / 2);
                m[3] = whole[3] < most ? whole[3] : most;
            }
        }
    }
    double collisions = 0.0;
    for (int k = 0; k < 4; k++) {
        double owed = w[k] - (double)m[k];
        if (owed > MOST_OWED) {
            kept[NOT_MADE] += (owed - MOST_OWED) * each[k];
            owed = MOST_OWED;
        }
        kept[k] = owed;
        collisions += (double)m[k] * each[k];
    }
    kept[MADE] += collisions;
    if (over) kept[OVER_THE_LONGEST] += collisions;
    made[0] = (u32)m[0];
    made[1] = (u32)(order == 3 ? 2 * m[1] : m[1]);
    made[2] = (u32)m[2];
    made[3] = (u32)(m[2] + m[3]);
    return (u32)collisions;
}

/* A cell begins owed a random part of each thing that it makes, so that
 * its first step is right on average too, and the cells do not all make
 * a rare collision in the same step. */
DEV void owed_at_the_start(double *kept, u64 cell, const double *scheme, u32 k0, u32 k1) {
    u32 r[4], q[4];
    philox((u32)cell, (u32)(cell >> 32), FOR_WHAT_IS_OWED, 0, k0, k1, r);
    philox((u32)cell, (u32)(cell >> 32), FOR_WHAT_IS_OWED, 1, k0, k1, q);
    kept[0] = uniform(r[0], r[1]);
    kept[1] = uniform(r[2], r[3]);
    kept[2] = uniform(q[0], q[1]);
    kept[3] = uniform(q[2], q[3]);
    kept[NOT_MADE] = 0.0;
    kept[OVER_THE_LONGEST] = 0.0;
    kept[MADE] = 0.0;
    kept[AVERAGE] = scheme[PER_CELL] / room_of_a_cell(cell, scheme);
}

DEV u32 pairs_of_a_round(int round, const u32 *made) {
    return round == 1 ? made[0] : (round == 2 ? made[1] : made[3]);
}

/* ---- The places of a pair of a round. ----
 *
 * The particles of a cell are in a random order, and a step is its places
 * in that order (kernels.h). With c1 pairs in the first round, the places
 * 0 to c1 - 1 go with the places c1 to 2 c1 - 1, and the place j and the
 * place c1 + j are then a family of two.
 *
 * The second round pairs particles of the first round with fresh ones,
 * which lie from the place 2 c1 on. In the second order it is the last
 * round, and any of the first 2 c1 places will do. In the third order it
 * takes whole families: h2 of them, both members, and each family of two
 * and its two partners are then a family of four.
 *
 * The third round is the last. Its pairs of the groups 0 and 2 take a
 * particle of a family of four with a fresh one. A pair of the second
 * round left two particles in the group 2: one that had collided before
 * it and one that had not. Their laws are one law only where a collision
 * forgets which of its two particles is which, as that of Maxwell
 * molecules scattered evenly does; where a pair can be turned down, or
 * turns by a small angle, or holds two masses, they are two. So the third
 * round takes the two in turn, as many of the one as of the other: the
 * one that had collided before from the first pairs of the second round
 * on, the one that had not from its last pairs back. Its
 * pairs of two particles of the group 1 take the families of two that the
 * second round left: the first members of some with the first members of
 * as many others, and then their second members likewise. So no two
 * particles that have met are paired, and no place is in two pairs of a
 * round.
 */
DEV void places_of_a_pair(int order, int round, u64 s, const u32 *made, u64 *a, u64 *b) {
    u64 c1 = made[0];
    if (round == 1) {
        *a = s;
        *b = c1 + s;
        return;
    }
    if (round == 2) {
        u64 h2 = made[1] / 2;
        *a = (order == 2 || s < h2) ? s : c1 + (s - h2);
        *b = 2 * c1 + s;
        return;
    }
    u64 h2 = made[1] / 2, of_0_and_2 = made[2];
    if (s < of_0_and_2) {
        u64 t = s >> 1;
        if (s & 1) {
            *a = 2 * c1 + (2 * h2 - 1 - t);
        } else {
            *a = t < h2 ? t : c1 + (t - h2);
        }
        *b = 2 * c1 + 2 * h2 + s;
        return;
    }
    u64 c = s - of_0_and_2, of_1_and_1 = made[3] - of_0_and_2, families = c1 - h2;
    u64 w = of_1_and_1 < families / 2 ? of_1_and_1 : families / 2;
    if (c < w) {
        *a = h2 + c;
        *b = h2 + w + c;
    } else {
        c -= w;
        *a = c1 + h2 + c;
        *b = c1 + h2 + w + c;
    }
}

DEV u32 bits_of_a_cell(u64 n) {
    u32 bits = n > 1 ? (u32)BITS_OF(n - 1) : 0;
    return bits < 2 ? 2 : bits;
}

/* The key of the order of a cell in one part of a step. */
DEV u64 key_of_a_cell(u64 key, u32 part, u64 cell) {
    return splitmix(splitmix(key + part) ^ splitmix(cell));
}

DEV void pair_in_a_cell(double *velocities, const unsigned char *kinds, u64 start, u64 n, u32 bits, const u32 *keys, int order,
                        int round, u64 s, const u32 *made, u32 cell, u32 part, u32 step, u32 k0,
                        u32 k1, const double *gas) {
    u64 a, b;
    places_of_a_pair(order, round, s, made, &a, &b);
    collide_in_a_gas(velocities, kinds, start + order_of(a, n, bits, keys),
                     start + order_of(b, n, bits, keys), (u32)s, cell,
                     FOR_THE_ROUNDS + round + 4 * part, step, k0, k1, gas);
}

/* Whether that pair passes the test, with nothing made. */
DEV int test_in_a_cell(const double *velocities, const unsigned char *kinds, u64 start, u64 n,
                       u32 bits, const u32 *keys, int order, int round, u64 s, const u32 *made,
                       u32 cell, u32 part, u32 step, u32 k0, u32 k1, const double *gas) {
    u64 a, b;
    places_of_a_pair(order, round, s, made, &a, &b);
    return passes_the_test(velocities, kinds, start + order_of(a, n, bits, keys),
                           start + order_of(b, n, bits, keys), (u32)s, cell,
                           FOR_THE_ROUNDS + round + 4 * part, step, k0, k1, gas);
}

/* One thread for one pair: the cells are given `slots` threads each, as
 * many as the cell with the most pairs needs, and a thread whose cell has
 * fewer does nothing. For large cells. */
DEV void pair_of_a_slot(double *velocities, const unsigned char *kinds, const u32 *starts, const u32 *made, u64 thread,
                        u64 slots, int order, int round, u64 key, u32 part, u32 step, u32 k0,
                        u32 k1, const double *gas) {
    u64 cell = thread / slots;
    u64 s = thread - cell * slots;
    const u32 *of_the_cell = made + 4 * cell;
    if (s >= pairs_of_a_round(round, of_the_cell)) return;
    u64 start = starts[cell], n = starts[cell + 1] - start;
    u32 bits = bits_of_a_cell(n);
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(key_of_a_cell(key, part, cell), bits, keys);
    pair_in_a_cell(velocities, kinds, start, n, bits, keys, order, round, s, of_the_cell,
                   (u32)cell, part, step, k0, k1, gas);
}

/* The same with no thread left without a pair: `before` holds the pairs
 * of the round in the cells before each, and a thread finds its cell in
 * it by halving. Where the cells do not all make the same number of pairs,
 * a thread of `pair_of_a_slot` whose cell has no pair for it stands idle
 * beside those that collide, which costs where a collision is costly. */
DEV void pair_of_a_packed_thread(double *velocities, const unsigned char *kinds, const u32 *starts,
                                 const u32 *made, const u32 *before, u64 thread, u64 cells,
                                 int order, int round, u64 key, u32 part, u32 step, u32 k0, u32 k1,
                                 const double *gas) {
    u64 low = 0, high = cells;
    while (high - low > 1) {
        u64 middle = (low + high) / 2;
        if (before[middle] <= thread)
            low = middle;
        else
            high = middle;
    }
    u64 cell = low;
    u64 s = thread - before[cell];
    const u32 *of_the_cell = made + 4 * cell;
    u64 start = starts[cell], n = starts[cell + 1] - start;
    u32 bits = bits_of_a_cell(n);
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(key_of_a_cell(key, part, cell), bits, keys);
    pair_in_a_cell(velocities, kinds, start, n, bits, keys, order, round, s, of_the_cell,
                   (u32)cell, part, step, k0, k1, gas);
}

/* The same in two halves, for a collision that costs much in a gas
 * whose pairs are put to the test: a pair that is turned down would stand
 * idle beside those that are made, as a thread with no pair would. So the
 * pairs of the round are first only asked, each writing whether it
 * passes; those that pass are gathered, and `pair_of_a_packed_thread`
 * makes them with no thread waiting. No particle is in two pairs of a
 * round, so the answers are those the pairs would give when made. */
DEV void test_of_a_packed_thread(const double *velocities, const unsigned char *kinds,
                                 const u32 *starts, const u32 *made, const u32 *before, u64 thread,
                                 u64 cells, int order, int round, u64 key, u32 part, u32 step,
                                 u32 k0, u32 k1, const double *gas, unsigned char *passed) {
    u64 low = 0, high = cells;
    while (high - low > 1) {
        u64 middle = (low + high) / 2;
        if (before[middle] <= thread)
            low = middle;
        else
            high = middle;
    }
    u64 cell = low;
    u64 s = thread - before[cell];
    const u32 *of_the_cell = made + 4 * cell;
    u64 start = starts[cell], n = starts[cell + 1] - start;
    u32 bits = bits_of_a_cell(n);
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(key_of_a_cell(key, part, cell), bits, keys);
    passed[thread] = (unsigned char)test_in_a_cell(velocities, kinds, start, n, bits, keys, order,
                                                   round, s, of_the_cell, (u32)cell, part, step,
                                                   k0, k1, gas);
}

/* ---- Rounds that do not wait for their slowest pair. ----
 *
 * Where a collision is followed along its path, a few pairs take many
 * times the steps of the others, and the threads of a round are done when
 * the slowest is. So a round gives each path a budget of steps. A pair
 * whose path is not at its end by then is carried: it is written down
 * with how far it came, and gone on with beside the pairs of the rounds
 * that follow, each time for the budget again.
 *
 * The gas is to be the one that the rounds leave when each waits. A pair
 * is made from the velocities that its two particles have after every
 * earlier pair of theirs, and from nothing else. So a particle of a
 * carried pair is not to be in a later pair until the carried one is
 * made: a later pair that holds such a particle is kept back, carried
 * too, and made when its particles are let go. Two numbers for each
 * particle keep the order: `turns`, the carried pairs that have asked for
 * it, and `served`, those of them that are done with. A carried pair
 * takes the next turn of each of its particles, and is made when both
 * have served all the turns before its own. A particle is free when the
 * two numbers are equal. No particle is in two pairs of a round, so no
 * two threads of a round ask for the turns of one particle.
 *
 * A step may be made in several parts, each with its rounds, and no
 * flight between them. The carried pairs go from part to part, and are
 * all made before the particles fly.
 *
 * The carried pairs are kept in two lists. A round goes on with those of
 * one list, and writes into the other those that it carries on and the
 * new ones, so that the pairs still carried lie side by side and fill
 * their threads. Three numbers are counted up by the threads as they
 * write: the pairs that passed the test, the pairs written into the
 * other list, and the new ones among them. They are never set back: each
 * kernel is told where they stood, and the processor asks for them once
 * a round.
 */
#define WAITING 0
#define ON_ITS_PATH 1
#define AT_ITS_END 2

#define PASSED 0
#define WRITTEN 1
#define NEW 2

typedef struct {
    u32 first, second, c0, c1, c2, turn_of_first, turn_of_second, state;
    PATH path;
} CARRIED;

/* The two particles of a pair of a round, by its thread among the pairs
 * of the round counted up, with its number in its cell and its cell. */
DEV void particles_of_a_packed_thread(const u32 *starts, const u32 *made, const u32 *before,
                                      u64 thread, u64 cells, int order, int round, u64 key,
                                      u32 part, u64 *first, u64 *second, u32 *number, u32 *of) {
    u64 low = 0, high = cells;
    while (high - low > 1) {
        u64 middle = (low + high) / 2;
        if (before[middle] <= thread)
            low = middle;
        else
            high = middle;
    }
    u64 cell = low;
    u64 s = thread - before[cell];
    u64 start = starts[cell], n = starts[cell + 1] - start;
    u32 bits = bits_of_a_cell(n);
    u32 keys[MOST_ROUNDS];
    keys_of_the_order(key_of_a_cell(key, part, cell), bits, keys);
    u64 a, b;
    places_of_a_pair(order, round, s, made + 4 * cell, &a, &b);
    *first = start + order_of(a, n, bits, keys);
    *second = start + order_of(b, n, bits, keys);
    *number = (u32)s;
    *of = (u32)cell;
}

/* A pair is written down as carried, and takes the next turn of each of
 * its particles. */
DEV CARRIED *write_down(CARRIED *next, u32 *counts, u32 written_before, u64 first, u64 second,
                        u32 s, u32 cell, u32 c2, u32 *turns, u32 state) {
    CARRIED *c = next + (u32)(NEXT_OF(counts + WRITTEN) - written_before);
    NEXT_OF(counts + NEW);
    c->first = (u32)first;
    c->second = (u32)second;
    c->c0 = s;
    c->c1 = cell;
    c->c2 = c2;
    c->turn_of_first = turns[first]++;
    c->turn_of_second = turns[second]++;
    c->state = state;
    c->path.begun = 0;
    return c;
}

/* A pair of a round is asked. If one of its particles is not free, it is
 * kept back: written down as waiting. Else, if it passes the test, its
 * thread is written among those that passed. `held` says whether any
 * particle is held at all. */
DEV void ask_a_packed_thread(const double *velocities, const unsigned char *kinds,
                             const u32 *starts, const u32 *made, const u32 *before, u64 thread,
                             u64 cells, int order, int round, u64 key, u32 part, u32 step, u32 k0,
                             u32 k1, const double *gas, int held, u32 *turns, const u32 *served,
                             u32 *passed, CARRIED *next, u32 *counts, u32 passed_before,
                             u32 written_before) {
    u64 first, second;
    u32 s, cell;
    particles_of_a_packed_thread(starts, made, before, thread, cells, order, round, key, part,
                                 &first, &second, &s, &cell);
    u32 c2 = FOR_THE_ROUNDS + round + 4 * part;
    if (held && (turns[first] != served[first] || turns[second] != served[second])) {
        write_down(next, counts, written_before, first, second, s, cell, c2, turns, WAITING);
        return;
    }
    if (passes_the_test(velocities, kinds, first, second, s, cell, c2, step, k0, k1, gas))
        passed[(u32)(NEXT_OF(counts + PASSED) - passed_before)] = (u32)thread;
}

/* A pair that passed is made with a budget of steps for its path, and
 * carried if that is not enough. */
DEV void pair_for_a_while(double *velocities, const unsigned char *kinds, const u32 *starts,
                          const u32 *made, const u32 *before, u64 thread, u64 cells, int order,
                          int round, u64 key, u32 part, u32 step, u32 k0, u32 k1,
                          const double *gas, int budget, u32 *turns, CARRIED *next, u32 *counts,
                          u32 written_before) {
    u64 first, second;
    u32 s, cell;
    particles_of_a_packed_thread(starts, made, before, thread, cells, order, round, key, part,
                                 &first, &second, &s, &cell);
    u32 c2 = FOR_THE_ROUNDS + round + 4 * part;
    PATH path;
    path.begun = 0;
    if (collide_for_a_while(velocities, kinds, first, second, s, cell, c2, step, k0, k1, gas,
                            &path, budget))
        return;
    CARRIED *c = write_down(next, counts, written_before, first, second, s, cell, c2, turns,
                            ON_ITS_PATH);
    c->path = path;
}

/* A carried pair is gone on with: begun if it waited and its turn has
 * come, and followed for the budget. */
DEV void go_on_with(double *velocities, const unsigned char *kinds, CARRIED *c,
                    const u32 *served, u32 step, u32 k0, u32 k1, const double *gas, int budget) {
    if (c->state == AT_ITS_END) return;
    if (c->state == WAITING &&
        (served[c->first] != c->turn_of_first || served[c->second] != c->turn_of_second))
        return;
    int done = collide_for_a_while(velocities, kinds, c->first, c->second, c->c0, c->c1, c->c2,
                                   step, k0, k1, gas, &c->path, budget);
    c->state = done ? AT_ITS_END : ON_ITS_PATH;
}

/* The particles of a carried pair that is made are let go, and a pair
 * that is not made is written into the other list. This comes after all
 * the threads that go on with pairs are done, so that none of them sees
 * a particle let go before its velocity is written. */
DEV void let_go_of(const CARRIED *c, u32 *served, CARRIED *next, u32 *counts,
                   u32 written_before) {
    if (c->state == AT_ITS_END) {
        served[c->first]++;
        served[c->second]++;
    } else {
        next[(u32)(NEXT_OF(counts + WRITTEN) - written_before)] = *c;
    }
}

/* One thread for one cell: all the parts of its step and all their rounds,
 * one pair after another. The same gas as by slots, to the last bit. For
 * small cells. */
DEV void rounds_of_a_cell(double *velocities, const unsigned char *kinds, const u32 *starts,
                          double *kept, u64 cell, const double *scheme, u64 key, u32 step, u32 k0,
                          u32 k1, const double *gas) {
    u64 start = starts[cell], n = starts[cell + 1] - start;
    int order = (int)scheme[SCHEME];
    u32 parts = (u32)scheme[PARTS];
    u32 bits = bits_of_a_cell(n);
    for (u32 part = 0; part < parts; part++) {
        u32 made[4];
        if (plan_of_a_cell(n, cell, scheme, kept + KEPT * cell, made) == 0) continue;
        u32 keys[MOST_ROUNDS];
        keys_of_the_order(key_of_a_cell(key, part, cell), bits, keys);
        for (int round = 1; round <= order; round++) {
            u32 pairs = pairs_of_a_round(round, made);
            for (u32 s = 0; s < pairs; s++)
                pair_in_a_cell(velocities, kinds, start, n, bits, keys, order, round, s, made,
                               (u32)cell, part, step, k0, k1, gas);
        }
    }
}

/* ---- Bird's scheme in the cells of a flow. ----
 *
 * The pairs of all the cells are numbered one after another, cell by
 * cell: `before` holds the pairs of the cells before each. The pair `p`
 * draws its two particles and makes its collision from its number, so the
 * gas is the same however the pairs are shared out among the threads. */
DEV void pair_of_bird_in_a_cell(u64 pair, u64 start, u64 n, u32 k0, u32 k1, u32 step, u32 *first,
                                u32 *second) {
    u32 r[4];
    philox((u32)pair, (u32)(pair >> 32), FOR_THE_PAIRS_OF_BIRD, step, k0, k1, r);
    u64 i = MULHI64(((u64)r[0] << 32) | r[1], n);
    u64 j = MULHI64(((u64)r[2] << 32) | r[3], n - 1);
    if (j >= i) j++;
    *first = (u32)(start + i);
    *second = (u32)(start + j);
}

DEV void pair_of_bird_of_a_slot(const u32 *starts, const u32 *made, const u32 *before, u64 thread,
                                u64 slots, u32 k0, u32 k1, u32 step, u32 *first, u32 *second) {
    u64 cell = thread / slots;
    u64 s = thread - cell * slots;
    if (s >= made[4 * cell]) return;
    u64 pair = before[cell] + s;
    pair_of_bird_in_a_cell(pair, starts[cell], starts[cell + 1] - starts[cell], k0, k1, step,
                           first + pair, second + pair);
}

/* One thread for one cell, its pairs one after another: Bird's scheme as
 * it is written. `most` cuts the pairs of a cell short, for timing a part
 * of a step where the whole would take too long. */
DEV void cell_of_bird_in_a_flow(double *velocities, const unsigned char *kinds, const u32 *starts,
                                const u32 *made, const u32 *before, u64 cell, u32 most, u32 k0,
                                u32 k1, u32 step, const double *gas) {
    u64 start = starts[cell], n = starts[cell + 1] - start;
    u32 pairs = made[4 * cell] < most ? made[4 * cell] : most;
    for (u32 s = 0; s < pairs; s++) {
        u64 pair = before[cell] + s;
        u32 first, second;
        pair_of_bird_in_a_cell(pair, start, n, k0, k1, step, &first, &second);
        collide_in_a_gas(velocities, kinds, first, second, (u32)pair, (u32)(pair >> 32),
                         FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, gas);
    }
}

/* Bird's pairs in batches (kernels.h), in a gas that is given: a pair
 * that both its particles kept is made, and lets them go. */
DEV int make_in_a_gas_if_held(double *velocities, const unsigned char *kinds, u64 pair,
                              const u32 *first, const u32 *second, u32 *held_by, u32 k0, u32 k1,
                              u32 step, const double *gas) {
    u32 a = first[pair], b = second[pair];
    if (held_by[a] != (u32)pair || held_by[b] != (u32)pair) return 0;
    collide_in_a_gas(velocities, kinds, a, b, (u32)pair, (u32)(pair >> 32),
                     FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, gas);
    held_by[a] = UNCLAIMED;
    held_by[b] = UNCLAIMED;
    return 1;
}

/* For a collision that costs much: a pair marked to be made in this
 * batch that the test turns down is done, and is not handed to the
 * threads that make the others. Two pairs of a batch hold no particle in
 * common, so the answer is the one the pair would give when made. */
DEV void turn_down_if_marked(const double *velocities, const unsigned char *kinds, u64 pair,
                             const u32 *first, const u32 *second, unsigned char *made, u32 k0,
                             u32 k1, u32 step, const double *gas) {
    if (made[pair] == 2 &&
        !passes_the_test(velocities, kinds, first[pair], second[pair], (u32)pair,
                         (u32)(pair >> 32), FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, gas))
        made[pair] = 1;
}

DEV void collision_of_bird_in_a_gas(double *velocities, const unsigned char *kinds, u64 pair,
                                    const u32 *first, const u32 *second, u32 k0, u32 k1, u32 step,
                                    const double *gas) {
    collide_in_a_gas(velocities, kinds, first[pair], second[pair], (u32)pair, (u32)(pair >> 32),
                     FOR_THE_COLLISIONS_OF_BIRD, step, k0, k1, gas);
}
