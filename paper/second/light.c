/* A small path tracer for the drawings of the paper's second version.

       clang -O3 -ffast-math -std=c11 light.c -o light -lm -lpthread
       ./light scene.bin picture.bin

   Balls, round bars and triangles stand on white paper in the light of an
   even sky and of one broad lamp. The paper itself is not drawn: only the
   shadow that falls on it is, so that a picture has no edge on the page.
   light.py writes the scene and reads the picture. */

#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdatomic.h>

typedef struct { float x, y, z; } V;
static inline V v(float x, float y, float z) { return (V){x, y, z}; }
static inline V add(V a, V b) { return v(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline V sub(V a, V b) { return v(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline V mul(V a, float s) { return v(a.x * s, a.y * s, a.z * s); }
static inline V had(V a, V b) { return v(a.x * b.x, a.y * b.y, a.z * b.z); }
static inline float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V cross(V a, V b) { return v(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline V unit(V a) { return mul(a, 1.0f / sqrtf(dot(a, a) + 1e-30f)); }
static inline float at(V a, int k) { return k == 0 ? a.x : k == 1 ? a.y : a.z; }

/* What a thing is made of. `clear` is the share of the light that goes
   straight through it when it is seen square on, `glow` the share of its
   colour that it has by itself, without light. */
typedef struct { float shine, rough, clear, glow; int32_t picture, smooth, shadow, spare; } Stuff;
typedef struct { float c[3], r, rgb[3]; int32_t stuff; } Ball;
typedef struct { float a[3], r, b[3], s, rgb[3], rgb2[3]; int32_t stuff; } Bar;
typedef struct { float p[3][3], n[3][3], uv[3][2], rgb[3][3]; int32_t stuff; } Tri;
typedef struct {
    int32_t wide, high, samples, bounces, balls, bars, tris, stuffs, pictures, flat, paper, spare;
    float eye[3], right[3], up[3], ahead[3], half, level, lamp[3], spread, lamp_share, shade, blue, far;
} Head;

static Head H;
static Stuff *S;
static Ball *B;
static Bar *R;
static Tri *T;
typedef struct { int w, h; uint8_t *px; } Picture;
static Picture *P;

/* ---- the tree of boxes ---- */
typedef struct { float lo[3], hi[3]; int32_t first, count, right; } Node;
static Node *N;
static int32_t *order, nodes;
typedef struct { float lo[3], hi[3], mid[3]; } Box;
static Box *X;

static void grow(float *lo, float *hi, const float *a, const float *b) {
    for (int k = 0; k < 3; k++) { if (a[k] < lo[k]) lo[k] = a[k]; if (b[k] > hi[k]) hi[k] = b[k]; }
}
static float area(const float *lo, const float *hi) {
    float a = hi[0] - lo[0], b = hi[1] - lo[1], c = hi[2] - lo[2];
    return a < 0 ? 0 : a * b + b * c + c * a;
}
static int32_t build(int first, int count) {
    int32_t me = nodes++;
    Node n;
    float clo[3] = {1e30f, 1e30f, 1e30f}, chi[3] = {-1e30f, -1e30f, -1e30f};
    for (int k = 0; k < 3; k++) { n.lo[k] = 1e30f; n.hi[k] = -1e30f; }
    for (int i = first; i < first + count; i++) { Box *b = &X[order[i]]; grow(n.lo, n.hi, b->lo, b->hi); grow(clo, chi, b->mid, b->mid); }
    n.first = first; n.count = count; n.right = 0;
    if (count > 3) {
        float best = 1e30f; int axis = -1, cut = 0;
        enum { BINS = 16 };
        for (int k = 0; k < 3; k++) {
            float wide = chi[k] - clo[k];
            if (wide < 1e-9f) continue;
            float lo[BINS][3], hi[BINS][3]; int c[BINS] = {0};
            for (int b = 0; b < BINS; b++) for (int j = 0; j < 3; j++) { lo[b][j] = 1e30f; hi[b][j] = -1e30f; }
            for (int i = first; i < first + count; i++) {
                Box *x = &X[order[i]]; int b = (int)(BINS * 0.9999f * (x->mid[k] - clo[k]) / wide);
                c[b]++; grow(lo[b], hi[b], x->lo, x->hi);
            }
            float la[BINS], l[3] = {1e30f, 1e30f, 1e30f}, h[3] = {-1e30f, -1e30f, -1e30f}; int lc[BINS], m = 0;
            for (int b = 0; b < BINS; b++) { grow(l, h, lo[b], hi[b]); m += c[b]; la[b] = area(l, h); lc[b] = m; }
            for (int j = 0; j < 3; j++) { l[j] = 1e30f; h[j] = -1e30f; }
            m = 0;
            for (int b = BINS - 1; b > 0; b--) {
                grow(l, h, lo[b], hi[b]); m += c[b];
                float cost = la[b - 1] * lc[b - 1] + area(l, h) * m;
                if (lc[b - 1] && m && cost < best) { best = cost; axis = k; cut = b; }
            }
        }
        if (axis >= 0) {
            float wide = chi[axis] - clo[axis]; int i = first, j = first + count - 1;
            while (i <= j) {
                int b = (int)(BINS * 0.9999f * (X[order[i]].mid[axis] - clo[axis]) / wide);
                if (b < cut) i++; else { int32_t t = order[i]; order[i] = order[j]; order[j--] = t; }
            }
            int some = i - first;
            if (some > 0 && some < count) {
                n.count = 0;
                build(first, some);
                n.right = build(first + some, count - some);
            }
        }
    }
    N[me] = n;
    return me;
}

/* ---- what a ray meets ---- */
typedef struct { float t; int32_t what; float u, w; V n; } Hit;

static inline void meet_ball(V o, V d, const Ball *b, int32_t id, float from, Hit *h) {
    V c = v(b->c[0], b->c[1], b->c[2]), q = sub(o, c);
    float m = dot(q, d); V e = sub(q, mul(d, m));
    float k = b->r * b->r - dot(e, e);
    if (k < 0) return;
    k = sqrtf(k);
    float t = -m - k;
    if (t < from) t = -m + k;
    if (t < from || t >= h->t) return;
    h->t = t; h->what = id; h->n = mul(sub(add(o, mul(d, t)), c), 1.0f / b->r);
}

/* A bar that may grow thinner: the hull of two balls (after Quilez). */
static inline void meet_bar(V ro, V rd, const Bar *b, int32_t id, float from, Hit *h) {
    V pa = v(b->a[0], b->a[1], b->a[2]), pb = v(b->b[0], b->b[1], b->b[2]);
    float ra = b->r, rb = b->s;
    /* From near the bar, so that the squares keep their digits. */
    float near = dot(sub(mul(add(pa, pb), 0.5f), ro), rd);
    V o2 = add(ro, mul(rd, near));
    V ba = sub(pb, pa), oa = sub(o2, pa), ob = sub(o2, pb);
    float rr = ra - rb, m0 = dot(ba, ba), m1 = dot(ba, oa), m2 = dot(ba, rd), m3 = dot(rd, oa), m5 = dot(oa, oa), m6 = dot(ob, rd), m7 = dot(ob, ob);
    float d2 = m0 - rr * rr;
    float k2 = d2 - m2 * m2, k1 = d2 * m3 - m1 * m2 + m2 * rr * ra, k0 = d2 * m5 - m1 * m1 + m1 * rr * ra * 2.0f - m0 * ra * ra;
    float q = k1 * k1 - k0 * k2;
    if (q < 0) return;
    float root = sqrtf(q);
    float t = (-k1 - root) / k2, y = m1 - ra * rr + t * m2;
    if (y > 0 && y < d2 && fabsf(k2) > 1e-12f) {
        if (t + near > from && t + near < h->t) {
            V p = add(oa, mul(rd, t));
            h->t = t + near; h->what = id; h->u = y / d2;
            h->n = unit(sub(mul(p, d2), mul(ba, y)));
        }
        return;
    }
    float h1 = m3 * m3 - m5 + ra * ra, h2 = m6 * m6 - m7 + rb * rb, got = 1e30f; V n = v(0, 0, 1); float u = 0;
    if (h1 > 0) { float s = -m3 - sqrtf(h1); if (s + near > from && s < got) { got = s; n = mul(add(oa, mul(rd, s)), 1.0f / ra); u = 0; } }
    if (h2 > 0) { float s = -m6 - sqrtf(h2); if (s + near > from && s < got) { got = s; n = mul(add(ob, mul(rd, s)), 1.0f / rb); u = 1; } }
    if (got + near < h->t) { h->t = got + near; h->what = id; h->n = n; h->u = u; }
}

static inline void meet_tri(V o, V d, const Tri *t, int32_t id, float from, Hit *h) {
    V a = v(t->p[0][0], t->p[0][1], t->p[0][2]), e1 = sub(v(t->p[1][0], t->p[1][1], t->p[1][2]), a), e2 = sub(v(t->p[2][0], t->p[2][1], t->p[2][2]), a);
    V p = cross(d, e2); float det = dot(e1, p);
    if (fabsf(det) < 1e-14f) return;
    float f = 1.0f / det; V s = sub(o, a); float u = f * dot(s, p);
    if (u < 0 || u > 1) return;
    V q = cross(s, e1); float w = f * dot(d, q);
    if (w < 0 || u + w > 1) return;
    float far = f * dot(e2, q);
    if (far < from || far >= h->t) return;
    h->t = far; h->what = id; h->u = u; h->w = w;
}

static int trace(V o, V d, float from, Hit *h) {
    h->what = -1;
    if (!nodes) return 0;
    float inv[3] = {1.0f / (fabsf(d.x) < 1e-12f ? 1e-12f : d.x), 1.0f / (fabsf(d.y) < 1e-12f ? 1e-12f : d.y), 1.0f / (fabsf(d.z) < 1e-12f ? 1e-12f : d.z)}, oo[3] = {o.x, o.y, o.z};
    int32_t stack[96], top = 0; stack[top++] = 0;
    int nb = H.balls, nr = H.bars;
    while (top) {
        const Node *n = &N[stack[--top]];
        float lo = from, hi = h->t;
        for (int k = 0; k < 3; k++) {
            float a = (n->lo[k] - oo[k]) * inv[k], b = (n->hi[k] - oo[k]) * inv[k];
            if (a > b) { float t = a; a = b; b = t; }
            if (a > lo) lo = a;
            if (b < hi) hi = b;
        }
        if (lo > hi) continue;
        if (n->count) {
            for (int i = n->first; i < n->first + n->count; i++) {
                int32_t id = order[i];
                if (id < nb) meet_ball(o, d, &B[id], id, from, h);
                else if (id < nb + nr) meet_bar(o, d, &R[id - nb], id, from, h);
                else meet_tri(o, d, &T[id - nb - nr], id, from, h);
            }
        } else { stack[top++] = n->right; stack[top++] = (int32_t)(n - N) + 1; }
    }
    return h->what >= 0;
}

/* ---- chance ---- */
typedef struct { uint64_t s, i; } Chance;
static inline float draw(Chance *c) {
    uint64_t old = c->s; c->s = old * 6364136223846793005ULL + (c->i | 1);
    uint32_t x = (uint32_t)(((old >> 18u) ^ old) >> 27u), r = (uint32_t)(old >> 59u);
    uint32_t y = (x >> r) | (x << ((-r) & 31));
    return (y >> 8) * (1.0f / 16777216.0f);
}
static void frame(V n, V *a, V *b) {
    float s = n.z >= 0 ? 1.0f : -1.0f, k = -1.0f / (s + n.z), m = n.x * n.y * k;
    *a = v(1.0f + s * n.x * n.x * k, s * m, -s * n.x); *b = v(m, s + n.y * n.y * k, -n.y);
}
static V scattered(V n, Chance *c) {
    float r = sqrtf(draw(c)), f = 6.2831853f * draw(c); V a, b; frame(n, &a, &b);
    float x = r * cosf(f), y = r * sinf(f);
    return unit(add(add(mul(a, x), mul(b, y)), mul(n, sqrtf(fmaxf(0, 1 - r * r)))));
}

typedef struct { V n, flat, colour; const Stuff *s; } Place;

static void look(const Hit *h, V d, Place *p) {
    int id = h->what;
    if (id < H.balls) { const Ball *b = &B[id]; p->n = p->flat = h->n; p->colour = v(b->rgb[0], b->rgb[1], b->rgb[2]); p->s = &S[b->stuff]; }
    else if (id < H.balls + H.bars) {
        const Bar *b = &R[id - H.balls]; p->n = p->flat = h->n; p->s = &S[b->stuff];
        float u = h->u; p->colour = v(b->rgb[0] * (1 - u) + b->rgb2[0] * u, b->rgb[1] * (1 - u) + b->rgb2[1] * u, b->rgb[2] * (1 - u) + b->rgb2[2] * u);
    } else {
        const Tri *t = &T[id - H.balls - H.bars]; float u = h->u, w = h->w, q = 1 - u - w;
        V a = v(t->p[0][0], t->p[0][1], t->p[0][2]);
        p->flat = unit(cross(sub(v(t->p[1][0], t->p[1][1], t->p[1][2]), a), sub(v(t->p[2][0], t->p[2][1], t->p[2][2]), a)));
        p->s = &S[t->stuff];
        p->n = p->s->smooth ? unit(v(q * t->n[0][0] + u * t->n[1][0] + w * t->n[2][0], q * t->n[0][1] + u * t->n[1][1] + w * t->n[2][1], q * t->n[0][2] + u * t->n[1][2] + w * t->n[2][2])) : p->flat;
        if (p->s->picture >= 0) {
            const Picture *c = &P[p->s->picture];
            float x = (q * t->uv[0][0] + u * t->uv[1][0] + w * t->uv[2][0]) * c->w - 0.5f, y = (1 - (q * t->uv[0][1] + u * t->uv[1][1] + w * t->uv[2][1])) * c->h - 0.5f;
            x = fminf(fmaxf(x, 0), c->w - 1.001f); y = fminf(fmaxf(y, 0), c->h - 1.001f);
            int i = (int)x, j = (int)y; float f = x - i, g = y - j, o[3];
            for (int k = 0; k < 3; k++) {
                #define PX(I, J) (c->px[3 * ((size_t)(J) * c->w + (I)) + k] * (1.0f / 255.0f))
                float s = (PX(i, j) * (1 - f) + PX(i + 1, j) * f) * (1 - g) + (PX(i, j + 1) * (1 - f) + PX(i + 1, j + 1) * f) * g;
                o[k] = s <= 0.04045f ? s / 12.92f : powf((s + 0.055f) / 1.055f, 2.4f);
            }
            p->colour = v(o[0], o[1], o[2]);
        } else p->colour = v(q * t->rgb[0][0] + u * t->rgb[1][0] + w * t->rgb[2][0], q * t->rgb[0][1] + u * t->rgb[1][1] + w * t->rgb[2][1], q * t->rgb[0][2] + u * t->rgb[1][2] + w * t->rgb[2][2]);
    }
    if (dot(p->flat, d) > 0) { p->flat = mul(p->flat, -1); p->n = mul(p->n, -1); }
    if (dot(p->n, d) > -0.02f) p->n = unit(sub(p->n, mul(d, dot(p->n, d) + 0.02f)));
}

/* The share that a clear thing keeps of the light: more at its rim, where
   one looks through it along its wall. */
static inline float kept(const Stuff *s, V n, V d) {
    if (s->clear <= 0) return 1;
    float c = fabsf(dot(n, d)); float a = 1 - s->clear;
    return 1 - powf(1 - a, 1.0f / fmaxf(c, 0.06f));
}

/* How much of the lamp reaches a place. */
static V lamp_at(V o, V n, Chance *c, float *cosine) {
    V a, b, l = v(H.lamp[0], H.lamp[1], H.lamp[2]); frame(l, &a, &b);
    float r = H.spread * sqrtf(draw(c)), f = 6.2831853f * draw(c);
    V d = unit(add(l, add(mul(a, r * cosf(f)), mul(b, r * sinf(f)))));
    *cosine = dot(n, d);
    V through = v(1, 1, 1);
    if (*cosine <= 0) return v(0, 0, 0);
    float from = 1e-4f;
    for (int k = 0; k < 12; k++) {
        Hit h; h.t = 1e30f;
        if (!trace(o, d, from, &h)) return through;
        Place p; look(&h, d, &p);
        if (p.s->shadow) {
            float keep = kept(p.s, p.n, d) * (p.s->shadow / 100.0f);
            if (keep > 0.995f) return v(0, 0, 0);
            through = had(through, v((1 - keep) + keep * 0.35f * p.colour.x * (p.s->clear > 0), (1 - keep) + keep * 0.35f * p.colour.y * (p.s->clear > 0), (1 - keep) + keep * 0.35f * p.colour.z * (p.s->clear > 0)));
        }
        from = h.t + 1e-4f;
    }
    return through;
}

/* The sky: even, a little less at its foot, with the paper under it. */
static inline float sky(V d) { return d.z > 0 ? 0.86f + 0.14f * d.z : 0.80f; }
/* What a shining thing sees of the lamp, a broad soft one. */
static inline float glint(V d) {
    float c = dot(d, v(H.lamp[0], H.lamp[1], H.lamp[2]));
    float x = (c - 0.90f) / 0.07f; x = x < 0 ? 0 : x > 1 ? 1 : x;
    return 3.2f * x * x * (3 - 2 * x);
}

static V path(V o, V d, float from, Chance *c, int left, int shiny, int *gone) {
    V sum = v(0, 0, 0), share = v(1, 1, 1);
    *gone = 0;
    float lamp = H.lamp_share / H.lamp[2], dome = (1 - H.lamp_share) / 0.953f;
    for (int k = 0, through = 0; k < left;) {
        Hit h; h.t = 1e30f;
        float ground = 1e30f;
        if (H.paper && d.z < -1e-6f) { float t = (H.level - o.z) / d.z; if (t > from) ground = t; }
        int got = trace(o, d, from, &h);
        if (!got || h.t > ground) {
            if (k == 0 && !through) { *gone = 1; return sum; }
            float light = ground < 1e29f ? 0.88f : dome * sky(d) + (shiny ? glint(d) : 0);
            return add(sum, mul(share, light));
        }
        Place p; look(&h, d, &p);
        float keep = kept(p.s, p.n, d);
        if (keep < 1 && draw(c) > keep) {
            from = h.t + 1e-4f;
            if (++through > 24) return sum;
            continue;
        }
        through++;
        V x = add(o, mul(d, h.t));
        if (p.s->glow > 0) {
            sum = add(sum, mul(had(share, p.colour), p.s->glow));
            share = mul(share, 1 - p.s->glow);
            if (p.s->glow >= 1) return sum;
        }
        float cosine = -dot(p.n, d), f = p.s->shine > 0 ? p.s->shine + (1 - p.s->shine) * powf(1 - cosine, 5) : 0;
        o = add(x, mul(p.flat, 1e-4f)); from = 1e-4f;
        if (f > 0 && draw(c) < f) {
            V r = sub(d, mul(p.n, 2 * dot(p.n, d)));
            if (p.s->rough > 0) r = unit(add(r, mul(scattered(r, c), p.s->rough)));
            if (dot(r, p.flat) <= 0) return sum;
            d = r; shiny = 1;
        } else {
            share = had(share, p.colour);
            float cl; V l = lamp_at(o, p.n, c, &cl);
            if (cl > 0) sum = add(sum, mul(had(share, l), lamp * cl));
            d = scattered(p.n, c); shiny = 0;
            if (dot(d, p.flat) <= 0) return sum;
        }
        k++;
        if (k > 2) { float q = fmaxf(share.x, fmaxf(share.y, share.z)); if (draw(c) > q) return sum; share = mul(share, 1 / fmaxf(q, 1e-3f)); }
    }
    return sum;
}

static float *out;
static atomic_int row;

static void *work(void *unused) {
    (void)unused;
    V e = v(H.eye[0], H.eye[1], H.eye[2]), rt = v(H.right[0], H.right[1], H.right[2]), up = v(H.up[0], H.up[1], H.up[2]), ah = v(H.ahead[0], H.ahead[1], H.ahead[2]);
    float lamp = H.lamp_share / H.lamp[2], dome = (1 - H.lamp_share) / 0.953f;
    int side = (int)ceilf(sqrtf((float)H.samples));
    for (int j; (j = atomic_fetch_add(&row, 1)) < H.high;) {
        for (int i = 0; i < H.wide; i++) {
            Chance c = {0x853c49e6748fea9bULL ^ ((uint64_t)(j * H.wide + i) * 0x9E3779B97F4A7C15ULL), 2 * (uint64_t)(j * H.wide + i) + 1};
            for (int k = 0; k < 4; k++) draw(&c);
            double r = 0, g = 0, b = 0, a = 0;
            for (int s = 0; s < side * side; s++) {
                float fx = (s % side + draw(&c)) / side, fy = (s / side + draw(&c)) / side;
                float px = (2.0f * (i + fx) / H.wide - 1.0f) * H.half * H.wide / H.high, py = (1.0f - 2.0f * (j + fy) / H.high) * H.half;
                V o, d;
                if (H.flat) { o = add(e, add(mul(rt, px), mul(up, py))); d = ah; }
                else { o = e; d = unit(add(ah, add(mul(rt, px), mul(up, py)))); }
                int gone; V l = path(o, d, 0, &c, H.bounces, 1, &gone);
                if (!gone) { r += fminf(l.x, 1.6f); g += fminf(l.y, 1.6f); b += fminf(l.z, 1.6f); a += 1; continue; }
                if (H.paper && d.z < -1e-6f) {
                    float t = (H.level - o.z) / d.z;
                    V x = add(o, mul(d, t)), n = v(0, 0, 1); x.z = H.level;
                    float cl; V q = lamp_at(x, n, &c, &cl);
                    float lit = (q.x + q.y + q.z) / 3 * lamp * cl;
                    V w = scattered(n, &c); int free; V m = path(x, w, 1e-4f, &c, 2, 0, &free);
                    float around = free ? dome * sky(w) : fminf((m.x + m.y + m.z) / 3, 1.0f);
                    float gone_dark = (1 - (lit + around)) * H.shade;
                    /* The shadow fades where the paper is far from all. */
                    a += gone_dark; r += gone_dark * 0.10f * (1 - H.blue); g += gone_dark * 0.10f * (1 - H.blue); b += gone_dark * (0.10f + 0.35f * H.blue);
                }
            }
            float *p = out + 4 * ((size_t)j * H.wide + i), n = side * side;
            p[0] = r / n; p[1] = g / n; p[2] = b / n; p[3] = a / n;
        }
    }
    return 0;
}

static void *get(FILE *f, size_t size, size_t count) {
    void *p = malloc(size * count + 64);
    if (count && fread(p, size, count, f) != count) { fprintf(stderr, "the scene ends too soon\n"); exit(1); }
    return p;
}

int main(int many, char **args) {
    if (many < 3) return 1;
    FILE *f = fopen(args[1], "rb");
    if (!f || fread(&H, sizeof H, 1, f) != 1) return 1;
    S = get(f, sizeof(Stuff), H.stuffs); B = get(f, sizeof(Ball), H.balls); R = get(f, sizeof(Bar), H.bars); T = get(f, sizeof(Tri), H.tris);
    P = malloc(sizeof(Picture) * (H.pictures + 1));
    for (int k = 0; k < H.pictures; k++) { int32_t s[2]; if (fread(s, 4, 2, f) != 2) return 1; P[k].w = s[0]; P[k].h = s[1]; P[k].px = get(f, 3, (size_t)s[0] * s[1]); }
    fclose(f);
    int all = H.balls + H.bars + H.tris;
    X = malloc(sizeof(Box) * (all + 1)); order = malloc(4 * (size_t)(all + 1)); N = malloc(sizeof(Node) * (2 * (size_t)all + 1));
    for (int i = 0; i < all; i++) {
        Box *x = &X[i]; order[i] = i;
        for (int k = 0; k < 3; k++) {
            if (i < H.balls) { x->lo[k] = B[i].c[k] - B[i].r; x->hi[k] = B[i].c[k] + B[i].r; }
            else if (i < H.balls + H.bars) { Bar *b = &R[i - H.balls]; x->lo[k] = fminf(b->a[k] - b->r, b->b[k] - b->s); x->hi[k] = fmaxf(b->a[k] + b->r, b->b[k] + b->s); }
            else { Tri *t = &T[i - H.balls - H.bars]; x->lo[k] = fminf(t->p[0][k], fminf(t->p[1][k], t->p[2][k])) - 1e-6f; x->hi[k] = fmaxf(t->p[0][k], fmaxf(t->p[1][k], t->p[2][k])) + 1e-6f; }
            x->mid[k] = 0.5f * (x->lo[k] + x->hi[k]);
        }
    }
    if (all) build(0, all);
    out = calloc((size_t)H.wide * H.high * 4, 4);
    pthread_t th[64]; int n = 10;
    char *t = getenv("THREADS"); if (t) n = atoi(t);
    for (int k = 0; k < n; k++) pthread_create(&th[k], 0, work, 0);
    for (int k = 0; k < n; k++) pthread_join(th[k], 0);
    f = fopen(args[2], "wb"); fwrite(out, 16, (size_t)H.wide * H.high, f); fclose(f);
    return 0;
}
