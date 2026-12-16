"""A stream of gas past a cylinder, in two dimensions.

The stream comes along x, faster than sound or not, and the cylinder sends
the particles that meet it back as a wall of one temperature does. Only
the half above the axis is followed, since the other is its mirror image
(flow_kernels.h, where the cells, the way in and the wall are written).

The units are those of the other flows, with the stream at the temperature
and the number density one: a length is a thermal speed, sqrt(R T), times
the mean time between two collisions of a molecule of the stream.

The published flow that it is held against is argon at Mach 10 past a
cylinder of 12 inches, by Lofthouse (2008, chapter 4): variable hard
spheres, a wall of 500 kelvin in a stream of 200, and four number
densities. `lofthouse` gives it by the label that the thesis gives it, and
`Units` takes the numbers of the solver to newtons and watts.
"""

import math

import gases
from flow import DIFFUSE, PAST_A_CYLINDER, SPECULAR  # noqa: F401
from path_theory import points_of_gauss

BOLTZMANN = 1.380649e-23
# The columns of `Flowed.field`.
FIELD = ("along", "across", "density", "speed_along", "speed_across", "temperature", "mach")


class Stream:
    """The stream and its cells.

    `radius` is that of the cylinder, `speed` that of the stream, and
    `wall` the temperature of the cylinder. The gas is followed out to a
    circle that crosses the axis `front` radii of the cylinder before its
    centre and `rear` radii behind it, in `along` columns of `across`
    cells; the last cell of a column is exp(`stretch`) times as thick as
    the first. `particles` is how many the undisturbed stream would have in
    the half circle, and the arrays hold `room` times as many. `hottest`
    is the temperature that the bound of the gas is taken at, with
    `fastest` thermal speeds: without it, that of the stream brought to
    rest."""

    shape = PAST_A_CYLINDER
    beam = (0.0, 0.0)
    halves = False
    flies = True
    averaged = 0
    given = None
    start_is_a_stream = True

    def __init__(
        self, name, radius, speed, wall, particles, time_step, across=200, along=360, front=2.7, rear=5.7,
        stretch=3.0, gas=None, room=1.6, hottest=None, fastest=6.0, end=DIFFUSE,
    ):
        self.name = name
        self.start = radius
        self.speed = speed
        self.wall = wall
        self.time_step = time_step
        self.layers, self.along = across, along
        self.stretch = stretch
        self.end = end
        self.gas = gas or gases.variable_hard_spheres()
        self.centre = 0.5 * (rear - front) * radius
        self.circle = 0.5 * (rear + front) * radius
        self.length = self.circle - radius
        self.width = self.length / across
        self.cells = across * along
        self.copies = 1
        at_rest = 1.0 + speed * speed / 5.0
        self.hottest = (hottest or max(at_rest, wall)) * (fastest / gases.FASTEST) ** 2
        self.bound = self.gas.bound(self.hottest)
        self.fraction = self.bound * time_step
        # The particles for a unit of area at the number density one.
        self.started = particles
        self.per_area = particles / (0.5 * math.pi * self.circle**2)
        self.particles = int(room * particles)
        volumes = self.volumes()
        mean = sum(volumes) / len(volumes)
        self.rooms = [mean / v for v in volumes]
        self.per_cell = self.per_area * mean
        # The way in: nobody comes from further off than this in a step.
        self.depth = min((speed + 6.0) * time_step, self.circle)
        self.candidates = self.per_area * 0.5 * math.pi * (self.circle**2 - (self.circle - self.depth) ** 2)

    def ray(self, angle):
        """From the wall to the circle, at an angle from downstream."""
        sine = self.centre * math.sin(angle)
        return self.centre * math.cos(angle) + math.sqrt(self.circle**2 - sine * sine) - self.start

    def edge(self, row):
        """The share of its ray at which a cell begins."""
        return (math.exp(self.stretch * row / self.layers) - 1.0) / (math.exp(self.stretch) - 1.0)

    def volumes(self):
        """Of every cell, column by column: the integral over its angle of
        half the difference of the squares of its two radii."""
        edges = [self.edge(row) for row in range(self.layers + 1)]
        turn = math.pi / self.along
        points = points_of_gauss(6)
        out = []
        for column in range(self.along):
            rays = [(self.ray((column + p) * turn), w * turn) for p, w in points]
            first = sum(w * ray for ray, w in rays)
            second = sum(w * ray * ray for ray, w in rays)
            for a, b in zip(edges, edges[1:]):
                out.append(self.start * (b - a) * first + 0.5 * (b * b - a * a) * second)
        return out

    def middle(self, cell):
        """The middle of a cell."""
        column, row = divmod(cell, self.layers)
        angle = (column + 0.5) * math.pi / self.along
        r = self.start + 0.5 * (self.edge(row) + self.edge(row + 1)) * self.ray(angle)
        return r * math.cos(angle), r * math.sin(angle)

    def numbers(self):
        """The flow as the kernels are given it (flow_kernels.h)."""
        return [
            float(self.shape), self.start, self.length, self.width, float(self.layers), math.pi, float(self.along),
            0.0, float(self.particles), self.time_step, float(self.end), 0.0, 0.0, 0.0, math.sqrt(self.wall), 0.0,
            0.0, self.speed, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, self.centre, self.circle,
            math.exp(self.stretch) - 1.0, self.layers / self.stretch, self.candidates, self.depth, float(self.started),
        ]


class Flowed:
    """What a stream has given its cylinder and held in its cells over
    `steps` steps, of which the cells were looked into at `looks`."""

    def __init__(self, stream, wall, cells, steps, looks):
        self.stream = stream
        self.wall, self.cells = wall, cells
        self.steps, self.looks = steps, looks

    def along_the_wall(self):
        """For each column from the front to the rear: the angle from the
        front in degrees, the pressure, the friction and the heat, in the
        units of the solver."""
        s = self.stream
        by = self.steps * s.time_step * s.per_area * s.start * math.pi / s.along
        out = []
        for column in range(s.along - 1, -1, -1):
            row = self.wall[column]
            out.append((180.0 - (column + 0.5) * 180.0 / s.along, row[1] / by, row[2] / by, row[3] / by))
        return out

    def coefficients(self):
        """The same over half the density times the speed squared, and the
        heat over half the density times its cube."""
        u = self.stream.speed
        return [(a, p / (0.5 * u * u), f / (0.5 * u * u), q / (0.5 * u**3)) for a, p, f, q in self.along_the_wall()]

    def drag(self):
        """Of the whole cylinder, for a unit of its length."""
        s = self.stream
        return 2.0 * sum(row[4] for row in self.wall) / (self.steps * s.time_step * s.per_area)

    def drag_coefficient(self):
        s = self.stream
        return self.drag() / (0.5 * s.speed**2 * 2.0 * s.start)

    def heat_at_the_front(self, degrees=1.0):
        rows = [row for row in self.along_the_wall() if row[0] < degrees]
        return sum(row[3] for row in rows) / len(rows)

    def density(self, cell):
        return self.cells[cell][0] * self.stream.rooms[cell] / (self.looks * self.stream.per_cell)

    def field(self):
        """For every cell the numbers of FIELD, with nothing known where
        no particle was seen."""
        s = self.stream
        out = []
        for cell, row in enumerate(self.cells):
            x, y = s.middle(cell)
            n = row[0]
            if n < 2.0:
                out.append((x / s.start, y / s.start, self.density(cell), None, None, None, None))
                continue
            u, v, w = row[1] / n, row[2] / n, row[3] / n
            warm = (row[4] + row[5] + row[6]) / n - u * u - v * v - w * w
            warm /= 3.0
            mach = math.sqrt((u * u + v * v) / (5.0 / 3.0 * warm)) if warm > 0.0 else None
            out.append((x / s.start, y / s.start, self.density(cell), u, v, warm, mach))
        return out

    def longest_fractions(self, top=0.001):
        """The collision fraction of a step in the densest cell and the
        one that a share `top` of the cells is over."""
        s = self.stream
        of = sorted((s.fraction * self.density(cell) for cell in range(len(self.cells))), reverse=True)
        return of[0], of[int(top * len(of))]


def follow(flow, settle, steps, every=1, clock=None, watch=None):
    """Takes a flow through `settle` steps, and then `steps` in which the
    wall and the cells are added up, the cells at every `every`th."""
    backend = flow.backend
    for k in range(settle):
        flow.step(clock)
        if watch and (k + 1) % 500 == 0:
            watch(flow)
    backend.forget_the_stream()
    looks = 0
    for k in range(steps):
        flow.step(clock)
        if (k + 1) % every == 0:
            backend.look_into_the_cells()
            looks += 1
        if watch and (k + 1) % 500 == 0:
            watch(flow)
    wall, cells = backend.of_the_stream()
    return Flowed(flow.gap, wall, cells, steps, looks)


# ------------------------------------------------------- the published flow

DIAMETER = 0.3048
# The number densities of the thesis by its labels, in molecules a cubic
# metre, with the drag in newtons and the heat at the front in watts for a
# square metre that it prints.
PUBLISHED = {
    0.002: (2.124e21, 187.6, 89800.0), 0.01: (4.247e20, 40.02, 39130.0),
    0.05: (8.494e19, 8.866, 15850.0), 0.25: (1.699e19, 2.092, 5926.0),
}
SPEED, COLD, WARM = 2624.0, 200.0, 500.0
MASS = 6.63e-26
OMEGA, SIZE, SIZE_AT = 0.734, 3.595e-10, 1000.0


class Units:
    """What one unit of the solver is in a stream of the thesis."""

    def __init__(self, density):
        self.speed = math.sqrt(BOLTZMANN * COLD / MASS)
        # A molecule of variable hard spheres collides so often in a second.
        rate = 4.0 * SIZE**2 * density * math.sqrt(math.pi * BOLTZMANN * SIZE_AT / MASS) * (COLD / SIZE_AT) ** (1.0 - OMEGA)
        self.length = self.speed / rate
        self.pressure = density * BOLTZMANN * COLD
        self.force = self.pressure * self.length
        self.heat = self.pressure * self.speed


# How the gas of each label is laid out: how far it is followed, its cells,
# and the time step.
LAID_OUT = {
    0.25: dict(front=7.0, rear=8.0, across=160, along=180, stretch=2.5, time_step=0.01),
    0.05: dict(front=2.9, rear=5.7, across=240, along=360, stretch=3.2, time_step=0.01),
    0.01: dict(front=2.0, rear=5.2, across=600, along=720, stretch=4.0, time_step=0.01),
}


def lofthouse(label, particles, finer=1.0, gas=None, **other):
    """The flow of the thesis by its label. `finer` divides the cells and
    the time step, for seeing what they leave."""
    density, _, _ = PUBLISHED[label]
    units = Units(density)
    how = dict(LAID_OUT[label])
    how["across"] = int(round(how["across"] * finer))
    how["along"] = int(round(how["along"] * finer))
    how["time_step"] /= finer
    how.update(other)
    stream = Stream(
        "argon at Mach 10 past a cylinder", 0.5 * DIAMETER / units.length, SPEED / units.speed, WARM / COLD, particles,
        gas=gas or gases.variable_hard_spheres(OMEGA), **how,
    )
    stream.units = units
    stream.label = label
    return stream
