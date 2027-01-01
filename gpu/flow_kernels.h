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
 *
 * A third flow is a stream past a cylinder, in two dimensions. There `x`
 * is the place along the stream and `z` the place across it, the velocity
 * is along x, across it and along the cylinder, and the particles are not
 * the same ones from step to step (below).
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
#define FOR_THE_STREAM 0x5354524Du
#define FOR_THE_TURNING 0x5455524Eu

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
/* Of a stream past a cylinder alone (below). */
#define CENTRE 26
#define RADIUS 27
#define STRETCH 28
#define PER_STRETCH 29
#define CANDIDATES 30
#define DEPTH 31
#define STARTED 32

/* The shape of the gap. */
#define PLANES 0
#define CYLINDERS 1
#define PAST_A_CYLINDER 2

/* Whether the flow is a stream past a cylinder. As with the force of a
 * table (kernels.h), a graphics processor has kernels for it alone. */
#if !defined(HDSMC_CUDA)
#define IS_A_STREAM(flow) ((int)(flow)[SHAPE] == PAST_A_CYLINDER)
#elif defined(HDSMC_STREAM)
#define IS_A_STREAM(flow) 1
#else
#define IS_A_STREAM(flow) 0
#endif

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
#define STREAMING 9

/* The numbers of a scheme: which it is (0 for Bird's, the order for
 * H-DSMC, and STAGES and the order for the stages of Runge and Kutta),
 * the collision fraction of a cell of the mean volume for each particle
 * that counts in it, the parts that a step is made in, and the shares of
 * the groups as polynomials of the collision fraction (four numbers for
 * each of the groups 1 to 3). Then how the particles of a cell are
 * counted for its number density: one fewer than it holds at the step, or
 * (AVERAGED, in steps) its mean over the steps before. And the rings
 * between two cylinders, which are not of one volume: how many lie across
 * the gap, where the first begins, how wide they are, and the radius of
 * the middle of the gap. PER_CELL is the particles of a cell of the mean
 * volume. SETTLED, where it is not nothing, has every cell begin with its
 * plan settled (settle_a_cell, below); at nothing a cell begins as it did
 * in every run made before the switch was there, to the last bit. Where
 * RINGS is below nothing the cells are of any volume, and from ROOMS on
 * the mean volume over that of each cell is given. */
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
#define SETTLED 21
#define ROOMS 22
#define STAGES 10

/* What a cell keeps from step to step: what its rounds are owed, what is
 * counted of it, and the mean of the particles that it has held. */
#define KEPT 8
#define NOT_MADE 4
#define OVER_THE_LONGEST 5
#define MADE 6
#define AVERAGE 7
#define MOST_OWED 4.0
/* The plans that a cell makes without its gas before its first step, where
 * it begins settled. */
#define SETTLING 64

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

/* ---- A stream past a cylinder. ----
 *
 * The axis of the cylinder is at the place nothing, and the stream comes
 * along x at the speed AMPLITUDE. The flow below is the mirror image of
 * the flow above, so only the upper half is kept: a particle that has
 * flown to the lower half is put at its mirror image. The gas is followed
 * out to a circle about the cylinder, whose centre may lie downstream of
 * its axis, so that less of the undisturbed stream is followed in front.
 *
 * The cells lie along rays from the axis, ALONG of them over the half
 * turn, and ACROSS cells on a ray from the wall to the circle. They are
 * thin at the wall and grow outwards: at the share s of the way along its
 * ray a place is in the cell log(1 + s STRETCH) PER_STRETCH.
 *
 * The particles that are outside the circle lie in one cell more, after
 * the others, where nothing collides. They are the store that the stream
 * takes its new particles from, and the number in the arrays is always
 * the same. */
DEV u32 cell_past_a_cylinder(double x, double y, const double *flow) {
    u32 across = (u32)flow[ACROSS], along = (u32)flow[ALONG];
    double from = flow[FROM], centre = flow[CENTRE], radius = flow[RADIUS];
    if (!((x - centre) * (x - centre) + y * y < radius * radius)) return across * along;
    double r = sqrt(x * x + y * y);
    double sine = centre * y / r;
    double ray = centre * x / r + sqrt(radius * radius - sine * sine) - from;
    double share = (r - from) / ray;
    u32 column = (u32)(atan2(y, x) / 3.141592653589793 * (double)along);
    u32 row = share > 0.0 ? (u32)(log(1.0 + share * flow[STRETCH]) * flow[PER_STRETCH]) : 0;
    if (column >= along) column = along - 1;
    if (row >= across) row = across - 1;
    return column * across + row;
}

DEV u32 cell_at(const double *x, const double *z, u64 particle, const double *flow) {
    if (IS_A_STREAM(flow)) return cell_past_a_cylinder(x[particle], z[particle], flow);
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

#ifdef HDSMC_MOLECULES
/* The turning of a molecule of a gas at a temperature (kernels.h): any
 * direction as likely, and half its square the energy of a rod that turns
 * two ways. `width` is the square root of the temperature, and `q` and
 * `p` are random numbers. */
DEV void turning_drawn(double *t, double width, const u32 *q, const u32 *p) {
    double size = width * sqrt(-2.0 * log(1.0 - uniform(q[0], q[1])));
    double cosine = 2.0 * uniform(q[2], q[3]) - 1.0;
    double sine = sqrt(1.0 - cosine * cosine);
    double angle = 6.283185307179586 * uniform(p[0], p[1]);
    t[0] = size * cosine;
    t[1] = size * sine * cos(angle);
    t[2] = size * sine * sin(angle);
}
#endif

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
 * STREAMING has the whole gas move along x at one speed, for a stream
 * that runs onto a wall and sends a shock wave back through itself.
 *
 * AS_GIVEN is the start of the flows between two cylinders: `given` holds,
 * for each ring across the gap, the share of the particles in the rings
 * up to it, the velocity of the gas around the axis and its thermal
 * speed, as the equations of a gas give them.
 *
 * Molecules that turn (kernels.h) start with the turning of the
 * temperature of the place, and with that of the temperature one in a gas
 * of two temperatures.
 */
DEV void start_of_a_flow(double *x, double *z, unsigned char *kinds, double *velocities,
                         u64 particle, const double *flow, const double *given, u32 k0, u32 k1) {
    u32 r[4], q[4], p[4];
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 0, k0, k1, r);
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 1, k0, k1, q);
    philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 2, k0, k1, p);
    if (IS_A_STREAM(flow)) {
        /* The stream everywhere in the half circle but in the cylinder,
         * and the other particles in the store. */
        double far = flow[RADIUS] * sqrt(uniform(p[0], p[1]));
        double angle = 3.141592653589793 * uniform(p[2], p[3]);
        double px = flow[CENTRE] + far * cos(angle), py = far * sin(angle), spare_one;
        two_normal(r[0], r[1], r[2], r[3], velocities + OF_A_PARTICLE * particle, velocities + OF_A_PARTICLE * particle + 1);
        two_normal(q[0], q[1], q[2], q[3], velocities + OF_A_PARTICLE * particle + 2, &spare_one);
        velocities[OF_A_PARTICLE * particle] += flow[AMPLITUDE];
#ifdef HDSMC_MOLECULES
        u32 t4[4], t5[4];
        philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 4, k0, k1, t4);
        philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 5, k0, k1, t5);
        turning_drawn(velocities + OF_A_PARTICLE * particle + 3, 1.0, t4, t5);
#endif
        int outside = (double)particle >= flow[STARTED] || px * px + py * py < flow[FROM] * flow[FROM];
        x[particle] = outside ? flow[CENTRE] + 2.0 * flow[RADIUS] : px;
        z[particle] = outside ? 0.0 : py;
        return;
    }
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

    double *v = velocities + OF_A_PARTICLE * particle;
    double spare;
    two_normal(r[0], r[1], r[2], r[3], v, v + 1);
    two_normal(q[0], q[1], q[2], q[3], v + 2, &spare);
    if (width != 1.0) {
        v[0] *= width;
        v[1] *= width;
        v[2] *= width;
    }
    double across = (at - from) / length;
#ifdef HDSMC_MOLECULES
    {
        u32 t4[4], t5[4];
        philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 4, k0, k1, t4);
        philox((u32)particle, (u32)(particle >> 32), FOR_THE_START_OF_A_FLOW, 5, k0, k1, t5);
        double warmth = width;
        if (profile == A_SLOPE_OF_TEMPERATURE) {
            double low = flow[LOW_WIDTH] * flow[LOW_WIDTH], high = flow[HIGH_WIDTH] * flow[HIGH_WIDTH];
            warmth *= sqrt(low + (high - low) * across);
        }
        turning_drawn(v + 3, warmth, t4, t5);
    }
#endif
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
    if (profile == STREAMING) v[0] += flow[AMPLITUDE];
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
 * next to no velocity along the wall. `sent` counts them.
 *
 * A molecule that turns (kernels.h) leaves the wall with the turning of
 * the temperature of the wall; one of a beam keeps its own. */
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
#ifdef HDSMC_MOLECULES
    u32 t0[4], t1[4];
    philox((u32)particle, 2 * hits, FOR_THE_WALLS ^ FOR_THE_TURNING, step, k0, k1, t0);
    philox((u32)particle, 2 * hits + 1, FOR_THE_WALLS ^ FOR_THE_TURNING, step, k0, k1, t1);
    turning_drawn(v + 3, flow[high ? HIGH_WIDTH : LOW_WIDTH], t0, t1);
#endif
}

/* ---- Flight between two planes: one particle for a time step. ----
 *
 * At a diffuse end the particle is sent back, and flies on for what is
 * left of the step. At a specular end it is turned back. */
DEV void flight_between_planes(double *x, double *velocities, int kind, u64 particle,
                               const double *flow, double time_step, u32 step, u32 k0, u32 k1,
                               u32 *sent) {
    double length = flow[LENGTH];
    double *v = velocities + OF_A_PARTICLE * particle;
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
    double *v = velocities + OF_A_PARTICLE * particle;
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

/* ---- Flight past a cylinder. ----
 *
 * What the wall is given is added up in `surface`, for each column of
 * cells: the particles that met it; the momentum that they gave it into
 * the wall, and along it from the front to the rear; the energy; and the
 * momentum along the stream.
 *
 * New particles come in as they would from a gas outside that is at rest
 * in the stream and has no end. At the end of a step such a gas would
 * have its particles anywhere inside the circle, with the velocities of
 * the stream, and those of them that were outside a step before are the
 * ones that came in. So the first particles of the store, CANDIDATES of
 * them, are each put at a place within DEPTH of the circle, as many as
 * the stream would have there, with a velocity of the stream; and one
 * that was inside a step before goes back to the store, since it is there
 * already. `inside` is the particles that were not in the store.
 *
 * A particle that the wall has sent back cannot meet it again in the same
 * flight. */
#define SURFACE 5

DEV u32 moved_past_a_cylinder(double *x, double *z, double *velocities, u64 particle, u64 inside,
                              const double *flow, double time_step, u32 step, u32 k0, u32 k1,
                              double *surface) {
    double *v = velocities + OF_A_PARTICLE * particle;
    double from = flow[FROM], centre = flow[CENTRE], radius = flow[RADIUS];
    u32 store = (u32)flow[ACROSS] * (u32)flow[ALONG];
    if (time_step > 0.0 && particle >= inside) {
        u64 number = particle - inside;
        if ((double)number >= flow[CANDIDATES]) return store;
        u32 p[4], r[4], q[4], s[4];
        philox((u32)particle, 0, FOR_THE_STREAM, step, k0, k1, p);
        philox((u32)particle, 1, FOR_THE_STREAM, step, k0, k1, r);
        philox((u32)particle, 2, FOR_THE_STREAM, step, k0, k1, q);
        philox((u32)particle, 3, FOR_THE_STREAM, step, k0, k1, s);
        /* The last of them stands for what is over a whole number. */
        if (uniform(s[0], s[1]) >= flow[CANDIDATES] - (double)number) return store;
        double low = radius - flow[DEPTH];
        double far = sqrt(low * low + (radius * radius - low * low) * uniform(p[0], p[1]));
        double angle = 3.141592653589793 * uniform(p[2], p[3]);
        double px = far * cos(angle), py = far * sin(angle);
        double w[3], spare;
        two_normal(r[0], r[1], r[2], r[3], w, w + 1);
        two_normal(q[0], q[1], q[2], q[3], w + 2, &spare);
        w[0] += flow[AMPLITUDE];
        double bx = px - w[0] * time_step, by = py - w[1] * time_step;
        if (bx * bx + by * by < radius * radius) return store;
        x[particle] = centre + px;
        z[particle] = py;
        v[0] = w[0];
        v[1] = w[1];
        v[2] = w[2];
#ifdef HDSMC_MOLECULES
        u32 t4[4], t5[4];
        philox((u32)particle, 4, FOR_THE_STREAM, step, k0, k1, t4);
        philox((u32)particle, 5, FOR_THE_STREAM, step, k0, k1, t5);
        turning_drawn(v + 3, 1.0, t4, t5);
#endif
        return cell_past_a_cylinder(x[particle], z[particle], flow);
    }
    double px = x[particle], py = z[particle], left = time_step;
    double toward = px * v[0] + py * v[1];
    if (time_step > 0.0 && toward < 0.0) {
        double planar = v[0] * v[0] + v[1] * v[1], beyond = px * px + py * py - from * from;
        double under = toward * toward - planar * beyond;
        double t = under >= 0.0 ? beyond / (sqrt(under) - toward) : left;
        if (t < 0.0) t = 0.0;
        if (t < left) {
            px += v[0] * t;
            py += v[1] * t;
            double r = sqrt(px * px + py * py);
            double nx = px / r, ny = py / r;
            px = from * nx;
            py = from * ny;
            double tx = py >= 0.0 ? ny : -ny, ty = py >= 0.0 ? -nx : nx;
            double came = v[0] * nx + v[1] * ny, slid = v[0] * tx + v[1] * ty;
            double energy = planar + v[2] * v[2], along_the_stream = v[0];
            double out = -came, along = slid, spare;
            if ((int)flow[LOW_END] != SPECULAR) {
                u32 r4[4], q[4];
                philox((u32)particle, 0, FOR_THE_WALLS, step, k0, k1, r4);
                philox((u32)particle, 1, FOR_THE_WALLS, step, k0, k1, q);
                two_normal(r4[0], r4[1], r4[2], r4[3], &along, &spare);
                along *= flow[LOW_WIDTH];
                v[2] = flow[LOW_WIDTH] * spare;
                out = flow[LOW_WIDTH] * sqrt(-2.0 * log(1.0 - uniform(q[0], q[1])));
#ifdef HDSMC_MOLECULES
                u32 t0[4], t1[4];
                philox((u32)particle, 0, FOR_THE_WALLS ^ FOR_THE_TURNING, step, k0, k1, t0);
                philox((u32)particle, 1, FOR_THE_WALLS ^ FOR_THE_TURNING, step, k0, k1, t1);
                turning_drawn(v + 3, flow[LOW_WIDTH], t0, t1);
#endif
            }
            v[0] = out * nx + along * tx;
            v[1] = out * ny + along * ty;
            u32 columns = (u32)flow[ALONG];
            u32 column = (u32)(atan2(fabs(py), px) / 3.141592653589793 * (double)columns);
            double *row = surface + SURFACE * (column < columns ? column : columns - 1);
            ADD_AT_ONCE(row, 1.0);
            ADD_AT_ONCE(row + 1, out - came);
            ADD_AT_ONCE(row + 2, slid - along);
            ADD_AT_ONCE(row + 3, 0.5 * (energy - v[0] * v[0] - v[1] * v[1] - v[2] * v[2]));
            ADD_AT_ONCE(row + 4, along_the_stream - v[0]);
            left -= t;
        }
    }
    px += v[0] * left;
    py += v[1] * left;
    if (py < 0.0) {
        py = -py;
        v[1] = -v[1];
    }
    x[particle] = px;
    z[particle] = py;
    return cell_past_a_cylinder(px, py, flow);
}

/* What a cell of a stream holds, added to its row of a table: its
 * particles, the three sums of their velocity, those of the squares, and
 * that of the product of the first two. One thread for a cell. */
#define LOOKED 8

DEV void look_into_a_cell(const double *velocities, const u32 *starts, u64 cell, double *table) {
    double s[LOOKED];
    for (int m = 0; m < LOOKED; m++) s[m] = 0.0;
    for (u64 i = starts[cell]; i < starts[cell + 1]; i++) {
        const double *v = velocities + OF_A_PARTICLE * i;
        for (int a = 0; a < 3; a++) {
            s[1 + a] += v[a];
            s[4 + a] += v[a] * v[a];
        }
        s[7] += v[0] * v[1];
    }
    s[0] = (double)(starts[cell + 1] - starts[cell]);
    for (int m = 0; m < LOOKED; m++) table[LOOKED * cell + m] += s[m];
}

/* Flight for a time step, and the cell that the particle ends in.
 * `inside` and `surface` are for a stream past a cylinder. */
DEV u32 moved(double *x, double *z, const unsigned char *kinds, double *velocities, u64 particle,
              const double *flow, double time_step, u32 step, u32 k0, u32 k1, u32 *sent,
              u64 inside, double *surface) {
    if (IS_A_STREAM(flow))
        return moved_past_a_cylinder(x, z, velocities, particle, inside, flow, time_step, step, k0,
                                     k1, surface);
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
 * for two gases that mix; and nothing. For molecules that turn
 * (kernels.h), which are of one kind, the last two are the energy of
 * the turning times the first component of the velocity, and the energy
 * of the turning, half the square of it. Between
 * two cylinders: the angular momentum of a unit of mass, r v_theta;
 * r v_r v_theta, which is what carries it across the gap; and r^2.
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
        const double *v = velocities + OF_A_PARTICLE * i;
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
#ifdef HDSMC_MOLECULES
            double turning = 0.5 * (v[3] * v[3] + v[4] * v[4] + v[5] * v[5]);
            s[9] += v[0] * turning;
            s[10] += turning;
#endif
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
        sum += velocities[OF_A_PARTICLE * i];
    }
    if (now != 0xFFFFFFFFu) ADD_AT_ONCE(of_the_cells + now, sum);
}

/* ---- The velocities of the particles by their place. ----
 *
 * A table of counts, over all the copies: `across` columns of the width
 * how[1] from the place how[0], and in each `bins` of the width how[3]
 * from the velocity how[2], of the component how[4] of the velocity. What
 * falls outside is left out. */
DEV void count_by_place_and_velocity(double x, const double *v, const double *how, u32 across,
                                     u32 bins, u32 *table) {
    double column = floor((x - how[0]) / how[1]);
    double bin = floor((v[(int)how[4]] - how[2]) / how[3]);
    if (column < 0.0 || bin < 0.0 || column >= (double)across || bin >= (double)bins) return;
    ADD_AT_ONCE(table + (u64)column * bins + (u64)bin, 1u);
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
 * between two planes, between two cylinders the radius of the middle of
 * the gap over that of the middle of the ring, and past a cylinder as it
 * is given. */
DEV double room_of_a_cell(u64 cell, const double *scheme) {
    if (scheme[RINGS] < 0.0) return scheme[ROOMS + cell];
    u64 rings = (u64)scheme[RINGS];
    if (rings == 0) return 1.0;
    double middle = scheme[FIRST_RING] + ((double)(cell % rings) + 0.5) * scheme[WIDTH_OF_A_RING];
    return scheme[MIDDLE_OF_THE_GAP] / middle;
}

/* Bound the whole collision interval before allocating any pairs. Flight
 * is over, so n stays fixed. With averaging, every substep moves the mean
 * towards n without passing it. Include both endpoints in the bound.
 * The largest unsigned value signals invalid input to the host. */
DEV u32 parts_for_a_cell(u64 n, u64 cell, const double *scheme, const double *kept) {
    if (n < 2) return 1;
    int order = (int)scheme[SCHEME];
    double counted = (double)(n - 1);
    if (scheme[AVERAGED] > 0.0) {
        double previous = kept[AVERAGE];
        if (!(previous >= 0.0)) return 0xffffffffu;
        counted = previous > (double)n ? previous : (double)n;
    }
    double whole = scheme[FRACTION] * room_of_a_cell(cell, scheme) * counted;
    double limit = order >= STAGES ? 1.0 : 2.0 / (order + 1);
    double ratio = whole / limit;
    if (!(ratio >= 0.0 && ratio <= 0x3fffffffu)) return 0xffffffffu;
    u32 parts = ratio > 1.0 ? (u32)ratio : 1u;
    /* Test the division used by the planner, including at an exact endpoint. */
    if (whole / (double)parts > limit) parts++;
    return parts;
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
    if (order >= STAGES) {
        /* A round has as many pairs as a step of Nanbu's scheme makes of
         * the part of the gas that takes it. */
        if (zeta > 1.0 + 1e-12) *over = 1;
        double part = (double)n / (order == STAGES + 2 ? 2.0 : 6.0);
        wanted[0] = 0.5 * part * zeta;
        wanted[1] = wanted[0];
        wanted[2] = part;
        if (order == STAGES + 3) wanted[3] = 4.0 * wanted[0];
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
 * For the stages of Runge and Kutta (below) `made` is the pairs of the
 * first round, those of the second, the particles of the part that makes
 * the two, and the pairs of the third round.
 *
 * `made` is then the pairs of the first round, the pairs of the second,
 * the pairs of the groups 0 and 2 in the third, and the pairs of the
 * third. Returns the collisions of the part. */
DEV u32 plan_from_what_is_owed(u64 n, u64 cell, const double *scheme, double *kept, u32 *made) {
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
    if (order >= STAGES && n >= 2) {
        /* The part that makes two steps, and what it and the part about it
         * have room for. */
        u64 most = order == STAGES + 2 ? n : n / 4;
        each[2] = 0.0;
        m[2] = whole[2] < most ? whole[2] : most;
        m[0] = whole[0] < m[2] / 2 ? whole[0] : m[2] / 2;
        m[1] = whole[1] < m[2] / 2 ? whole[1] : m[2] / 2;
        if (order == STAGES + 3) m[3] = whole[3] < 2 * m[2] ? whole[3] : 2 * m[2];
    } else if (n >= 2) {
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
    made[3] = (u32)(order >= STAGES ? m[3] : m[2] + m[3]);
    return (u32)collisions;
}

/* ---- A cell that begins settled. ----
 *
 * What a cell is owed, once it has made some steps, is not a random part
 * of each thing on its own. In a cell of fewer than about a hundred
 * particles the third round can pair no more of the groups 0 and 2 than
 * four for every family that the second round made, and in many a step
 * the second round makes none: so the cell stands owed more than half a
 * pair of them (0.86 of a pair at 50 particles and a collision fraction of
 * 0.4), and a cell that begins owed a random part of one makes too few in
 * its first step (0.71 of the 1.07 that it is to) and makes them up in the
 * steps after. Nothing is lost, but the gas is behind by about 0.03 of a
 * step from then on.
 *
 * So a cell that begins settled makes its plan SETTLING times over with
 * the particles that it holds when it is first planned with two or more,
 * and no gas is touched: it is then owed what it would be after as many
 * steps at that number. None of this is counted, and the mean of what the
 * cell has held is left as it was. Until then the cell is marked by what
 * its first round is owed, which is kept below nothing (it is never so
 * otherwise): -1 less the random part.
 *
 * Where a round is to make less than about a hundredth of a pair in a
 * step the cell is not quite settled by then, but there it stands owed
 * within 0.04 of a pair of the half that it begins with. */
DEV void settle_a_cell(u64 n, u64 cell, const double *scheme, double *kept) {
    double counted[4] = {kept[NOT_MADE], kept[OVER_THE_LONGEST], kept[MADE], kept[AVERAGE]};
    u32 made[4];
    for (int s = 0; s < SETTLING; s++) {
        plan_from_what_is_owed(n, cell, scheme, kept, made);
        kept[AVERAGE] = counted[3];
    }
    kept[NOT_MADE] = counted[0];
    kept[OVER_THE_LONGEST] = counted[1];
    kept[MADE] = counted[2];
}

DEV u32 plan_of_a_cell(u64 n, u64 cell, const double *scheme, double *kept, u32 *made) {
    if (kept[0] < 0.0 && n >= 2) {
        kept[0] = -kept[0] - 1.0;
        settle_a_cell(n, cell, scheme, kept);
    }
    return plan_from_what_is_owed(n, cell, scheme, kept, made);
}

/* A cell begins owed a random part of each thing that it makes, so that
 * the cells do not all make a rare collision in the same step, and so
 * that its first step is right on average too: which it is in a cell of
 * about a hundred particles or more, and in a smaller one where the cell
 * begins settled (above). */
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
    if (scheme[SETTLED] > 0.0) kept[0] = -1.0 - kept[0];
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

/* ---- The stages of Runge and Kutta, made of Nanbu's steps. ----
 *
 * A scheme of the order 2 or 3 to be held against H-DSMC (layout.py,
 * `Stages`). The order 2 sets half of the cell aside, and the other half
 * makes two steps of Nanbu's scheme. The order 3 sets a third aside; a
 * quarter of the rest makes two steps, and then all of the rest makes one.
 * The part that makes two steps is the first `made[2]` places of the
 * random order of the cell, and the rest of those that are not set aside
 * the places after it, four times as many in all.
 *
 * Each step is a plain one: its pairs are drawn from all of its part, so
 * the part is put in an order of its own for it, whatever the step before
 * made of it. Two particles that have met may meet again, as they may in
 * two steps of Nanbu's scheme, about once in as many pairs as the part has
 * particles. */
DEV u64 place_in_a_stage(int order, int round, u64 place, const u32 *made, const u32 *keys) {
    if (round == 1) return place;
    u64 part = round == 2 ? made[2] : 4 * (u64)made[2];
    u32 bits = bits_of_a_cell(part);
    u32 own[MOST_ROUNDS];
    keys_of_the_order(splitmix((((u64)keys[0] << 32) | keys[1]) + (u64)(order + round)), bits, own);
    return order_of(place, part, bits, own);
}

/* The two particles of a pair of a round, by their places in the cell as
 * its particles lie. */
DEV void members_of_a_pair(int order, int round, u64 s, const u32 *made, u64 n, u32 bits,
                           const u32 *keys, u64 *first, u64 *second) {
    u64 a, b;
    if (order >= STAGES) {
        u64 pairs = round == 1 ? made[0] : (round == 2 ? made[1] : made[3]);
        a = place_in_a_stage(order, round, s, made, keys);
        b = place_in_a_stage(order, round, pairs + s, made, keys);
    } else {
        places_of_a_pair(order, round, s, made, &a, &b);
    }
    *first = order_of(a, n, bits, keys);
    *second = order_of(b, n, bits, keys);
}

/* The key of the order of a cell in one part of a step. */
DEV u64 key_of_a_cell(u64 key, u32 part, u64 cell) {
    return splitmix(splitmix(key + part) ^ splitmix(cell));
}

DEV void pair_in_a_cell(double *velocities, const unsigned char *kinds, u64 start, u64 n, u32 bits, const u32 *keys, int order,
                        int round, u64 s, const u32 *made, u32 cell, u32 part, u32 step, u32 k0,
                        u32 k1, const double *gas) {
    u64 a, b;
    members_of_a_pair(order, round, s, made, n, bits, keys, &a, &b);
    collide_in_a_gas(velocities, kinds, start + a, start + b, (u32)s, cell,
                     FOR_THE_ROUNDS + round + 4 * part, step, k0, k1, gas);
}

/* Whether that pair passes the test, with nothing made. */
DEV int test_in_a_cell(const double *velocities, const unsigned char *kinds, u64 start, u64 n,
                       u32 bits, const u32 *keys, int order, int round, u64 s, const u32 *made,
                       u32 cell, u32 part, u32 step, u32 k0, u32 k1, const double *gas) {
    u64 a, b;
    members_of_a_pair(order, round, s, made, n, bits, keys, &a, &b);
    return passes_the_test(velocities, kinds, start + a, start + b, (u32)s, cell,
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
    PATH_OF_A_PAIR path;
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
    members_of_a_pair(order, round, s, made + 4 * cell, n, bits, keys, &a, &b);
    *first = start + a;
    *second = start + b;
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
    PATH_OF_A_PAIR path;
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
        for (int round = 1; round <= order % STAGES; round++) {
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

#ifdef HDSMC_MOLECULES
/* ---- For the checks of molecules that turn (molecule_checks.py). ----
 *
 * The energy of two molecules and what acts on them, by the function that
 * the paths use: nine numbers in, the centre of the first as the second
 * sees it and the two axes, and ten out, the energy, the push on the
 * first, and the two sums that the twists are made of (kernels.h). */
DEV void pull_for_the_checks(const double *places, u64 t, const double *gas, double *out) {
    const double *p = places + 9 * t;
    double *o = out + 10 * t;
    o[0] = pull_of_two_molecules(gas + FORCE, p, p + 3, p + 6, gas[REACH] * gas[REACH], o + 1, o + 4, o + 7);
}

/* A path from where it is given, by the function that the collisions
 * use: the eighteen numbers of a path in and out, and the energy that
 * the length of its steps is taken from. Its steps are written down,
 * under nothing if it is not at its end. */
DEV void path_for_the_checks(double *states, const double *energies, u64 t, const double *gas,
                             int budget, int *steps) {
    PATH_OF_TWO path;
    double *s = states + 18 * t;
    for (int k = 0; k < 3; k++) {
        path.r[k] = s[k];
        path.v[k] = s[3 + k];
        path.a[k] = s[6 + k];
        path.b[k] = s[9 + k];
        path.wa[k] = s[12 + k];
        path.wb[k] = s[15 + k];
    }
    path.n = 0;
    path.begun = 1;
    int ended = follow_two_molecules(&path, energies[t], gas, budget);
    for (int k = 0; k < 3; k++) {
        s[k] = path.r[k];
        s[3 + k] = path.v[k];
        s[6 + k] = path.a[k];
        s[9 + k] = path.b[k];
        s[12 + k] = path.wa[k];
        s[15 + k] = path.wb[k];
    }
    steps[t] = ended ? path.n : -path.n;
}

/* The particles 2p and 2p + 1 as the pair p: put to the test of the gas,
 * and made if it passes, by the function that the schemes use. The steps
 * of its path are written down, nothing for a pair that was turned down. */
DEV void pair_for_the_checks(double *velocities, const unsigned char *kinds, u64 p, u32 k0, u32 k1,
                             const double *gas, int *steps) {
    PATH_OF_TWO path;
    path.begun = 0;
    path.n = 0;
    collide_for_a_while(velocities, kinds, 2 * p, 2 * p + 1, (u32)p, (u32)(p >> 32), 7, 0, k0, k1,
                        gas, &path, -1);
    steps[p] = path.begun ? path.n : 0;
}
#endif
