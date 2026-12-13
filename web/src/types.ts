// What the kernel is asked and what it answers, with their types.
//
// These are the shapes that the Rust of `crates/tests` reads and writes as
// JSON (`request.rs`, `result.rs`, `lib.rs`), and the names are the ones
// used there. Nothing is computed on this side.

/** The numbers of the tests that the kernel runs. */
export type TestNumber =
  | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9
  | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19;

/** The gas of a test of a flow. */
export type Gas = "maxwell-molecules" | "hard-spheres" | "variable-hard-spheres";

/**
 * How the free flight and the collisions of a time step take their turns:
 * the flight of the whole step and then its collisions, or Strang's
 * splitting, half the flight on either side of the collisions.
 */
export type Turns = "in-turn" | "strang";

/** The orders of H-DSMC that a test takes. */
export type Order = 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8;

/**
 * A method for the collision step: Bird's DSMC, Nanbu's scheme, H-DSMC of
 * an order, the groups of H-DSMC with the exact weights of Eq. (24),
 * Bird's DSMC with its pairs in batches (Test 15 alone), or the time
 * relaxed Monte Carlo method of an order (Tests 1, 3, 5, 14 and 17).
 */
export type Method =
  | "bird"
  | "nanbu"
  | "exact-weights"
  | "bird-in-batches"
  | `hdsmc-${Order}`
  | `trmc-${Order}`;

/**
 * A request for a test. Only the number of the test is needed: whatever
 * else is left out is what the test itself gives, see `Described.request`.
 */
export interface Request {
  /** The number of the test in the article. */
  test: TestNumber;
  /** The particles of the cell. */
  particles?: number | null;
  /** The runs, which differ only in their seed. */
  runs?: number | null;
  /** The seed of the first run, a whole number below 2^53. */
  seed?: number | null;
  /** The collision fractions of the steps. */
  collision_fractions?: number[] | null;
  /** The methods. */
  methods?: Method[] | null;
  /**
   * How long the gas is followed: in mean collision times, and in Test 2
   * in mean times between the collisions of a beam particle.
   */
  time?: number | null;
  /** The share of the particles that are the beam. */
  beam_share?: number | null;
  /** The speed of the beam, in thermal speeds. */
  beam_speed?: number | null;
  /**
   * The cells between the two planes. This and what follows are of the
   * tests of a flow alone (5, 6, 8 to 13, and 16 and 17 where they make the
   * run of one of these): a test of one cell does not give them, and
   * `particles` is then all the particles of the flow.
   */
  cells?: number | null;
  /** The distance between the two planes. */
  length?: number | null;
  /** How long a steady flow is left to settle before it is measured. */
  settle?: number | null;
  gas?: Gas | null;
  /** The speed of the sliding wall, or of the wave. */
  wall_speed?: number | null;
  /** The temperatures of the two walls: of the one at x = 0 first. */
  wall_temperatures?: [number, number] | null;
  turns?: Turns[] | null;
  /**
   * The collision fraction of the run at a step so short that the method
   * no longer matters, made with Bird's scheme: 0 for no such run.
   */
  short_step?: number | null;
  /** The runs of the shear wave of Test 5: 0 for the sheared gas alone. */
  wave_runs?: number | null;
  /** The length of that wave. */
  wave_length?: number | null;
  /**
   * The radii of the inner and the outer cylinder, in the tests of a gas
   * between two cylinders, where `cells` are the shells between them.
   */
  radii?: [number, number] | null;
  /** The speeds of the surface of the inner cylinder: one flow for each. */
  wall_speeds?: number[] | null;
  /** The height of the gas along the axis of the cylinders. */
  height?: number | null;
  /** The layers that the height is cut into. */
  layers?: number | null;
  /**
   * The numbers of processors that the collisions of a step are made on,
   * one after another. This is of Test 15 alone, which times a step and is
   * not run in a browser.
   */
  processors?: number[] | null;
  /**
   * The earlier test whose run this one makes, with other methods and at
   * other steps: 5, 9 or 11 for Test 16, and 3 or 5 for Test 17. Not
   * written for any other test.
   */
  like_test?: number | null;
}

/** A number measured in several runs that differ only in their seed. */
export interface Measured {
  /** The mean of the runs. */
  mean: number;
  /** The spread of the runs about their mean: their standard deviation. */
  spread: number;
  /** How far the mean itself may be off. */
  error: number;
  /** The number of runs. */
  runs: number;
}

/** One point of a curve. */
export interface Point {
  /** Where the point is along the axis that the test names. */
  x: number;
  /** What the point is of, where the points of a curve differ (Test 4). */
  quantity: string | null;
  /** What was measured. */
  measured: Measured;
  /** The exact answer. */
  exact: number;
  /** What the method is to give, by its order, where that is known. */
  predicted: number | null;
  /** The measurement less the exact answer, run by run: the error. */
  off: Measured;
  /** The pairs that a step selected, for each particle (Test 14). */
  pairs_for_each_particle: number | null;
}

/** What the collision steps of a curve counted, over all its runs. */
export interface Counted {
  steps: number;
  /** The pairs selected, dummy collisions among them. */
  collisions: number;
  /** The pairs that the acceptance test turned down. */
  dummy_collisions: number;
  /** The pairs whose collision rate was above the bound. */
  above_the_bound: number;
  /** The pairs of two particles that had met already in their step. */
  kin_paired: number;
  /** The times an odd number could not be made even. */
  left_odd: number;
  /** The collisions that the cell had too few particles to make. */
  collisions_not_made: number;
  /** The particles owed to a group and not carried to the next step. */
  owed_let_go: number;
  /** The last four together, for every thousand collisions. */
  in_a_thousand: number;
  /** Whether that is no more than a cell large enough counts. */
  cells_large_enough: boolean;
  /**
   * The particles that the steps gave velocities drawn from a gas in
   * equilibrium, in the place of collisions: the time relaxed method alone
   * does. Left out where there were none.
   */
  replaced?: number;
}

/** The measurements of one method at one step, or along the steps. */
export interface Curve {
  /** What is measured along the curve. */
  quantity: string;
  method: Method;
  /** The name of the method, as the article writes it. */
  label: string;
  /** The collision fraction of every step, unless the curve is along it. */
  collision_fraction: number | null;
  /** The longest step that the method takes, if it has one. */
  longest_step: number | null;
  points: Point[];
  counted: Counted;
}

/** A line that is known and not measured. */
export interface Line {
  /** What the line is. */
  name: string;
  /** The quantity it is of, where a test has more than one. */
  quantity: string | null;
  /** The method it is for, if it is for one. */
  method: Method | null;
  /** The collision fraction it is for, if it is for one. */
  collision_fraction: number | null;
  x: number[];
  y: number[];
}

/** The result of a test. */
export interface TestResult {
  test: TestNumber;
  title: string;
  gas: string;
  /** The version of the code. */
  version: string;
  /** What the curves are drawn against. */
  x: string;
  particles: number;
  /** The seed of each run. */
  seeds: number[];
  /** Every other number that the test was run with, by its name. */
  parameters: Record<string, number>;
  curves: Curve[];
  lines: Line[];
  /**
   * Whether every curve had cells large enough for its order. A result
   * that had not is not to be shown as a result of the method.
   */
  cells_large_enough: boolean;
  notes: string[];
}

/** A test that can be run, and the request it runs with as it stands. */
export interface Described {
  test: TestNumber;
  title: string;
  gas: string;
  /**
   * The request of the test, with nothing left out. A test of one cell
   * gives no number of a flow.
   */
  request: Request;
  /**
   * Whether the test as it stands is sized for a browser: it runs in
   * about a second. The others are run ahead of time, and take minutes on
   * a laptop.
   */
  browser: boolean;
}

/** The version of the code, and the tests that can be run. */
export interface Description {
  version: string;
  tests: Described[];
}

/** A result, and how long the kernel took over it. */
export interface Ran {
  result: TestResult;
  /** The time in the kernel, in seconds. */
  seconds: number;
}
