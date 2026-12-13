// The kernel as a page gets it, checked in Node: it loads, it answers
// with the shapes of `types.ts`, and it gives to the last digit what the
// same tests give on this machine.
//
// Run with `npm test`, which builds both first.

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { readFileSync } from "node:fs";
import { test } from "node:test";
import { fileURLToPath } from "node:url";

import { Kernel, KernelError } from "../src/index.ts";
import type { Curve, Method, Request, TestNumber, TestResult } from "../src/index.ts";

const kernelFile = fileURLToPath(new URL("../dist/hdsmc.wasm", import.meta.url));
const nativeRunner = fileURLToPath(
  new URL("../../target/release/hdsmc-tests", import.meta.url),
);

/** Every test, and those that are sized for a page as they stand. */
const ALL_TESTS: TestNumber[] = [
  1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
];
const TESTS: TestNumber[] = [1, 2, 3, 4, 7, 8, 14];

const kernel = await Kernel.load(readFileSync(kernelFile));

/** What the tests give on this machine, as text. */
function native(request: string): string {
  try {
    return execFileSync(nativeRunner, [request], {
      encoding: "utf8",
      maxBuffer: 1 << 28,
    }).trimEnd();
  } catch (failure) {
    // The runner leaves with a failure when it answers with an error.
    const output = (failure as { stdout?: string }).stdout;
    if (typeof output === "string" && output.startsWith('{"error"')) {
      return output.trimEnd();
    }
    throw failure;
  }
}

function isNumber(value: unknown): value is number {
  return typeof value === "number" && Number.isFinite(value);
}

function checkMeasured(measured: TestResult["curves"][number]["points"][number]["measured"], runs: number) {
  assert.ok(isNumber(measured.mean) && isNumber(measured.spread) && isNumber(measured.error));
  assert.ok(measured.spread >= 0 && measured.error >= 0);
  assert.equal(measured.runs, runs);
}

function checkCurve(curve: Curve, result: TestResult) {
  assert.equal(typeof curve.quantity, "string");
  assert.match(curve.method, /^(bird|nanbu|exact-weights|bird-in-batches|hdsmc-[1-8]|trmc-[1-8])$/);
  assert.ok(curve.label.length > 0);
  assert.ok(curve.collision_fraction === null || isNumber(curve.collision_fraction));
  assert.ok(curve.longest_step === null || isNumber(curve.longest_step));
  assert.ok(curve.points.length > 0);
  for (const point of curve.points) {
    assert.ok(isNumber(point.x) && isNumber(point.exact));
    assert.ok(point.quantity === null || typeof point.quantity === "string");
    assert.ok(point.predicted === null || isNumber(point.predicted));
    assert.ok(
      point.pairs_for_each_particle === null || isNumber(point.pairs_for_each_particle),
    );
    checkMeasured(point.measured, result.seeds.length);
    checkMeasured(point.off, result.seeds.length);
  }
  const counted = curve.counted;
  for (const count of [
    counted.steps,
    counted.collisions,
    counted.dummy_collisions,
    counted.above_the_bound,
    counted.kin_paired,
    counted.left_odd,
    counted.collisions_not_made,
    counted.owed_let_go,
    counted.in_a_thousand,
  ]) {
    assert.ok(isNumber(count) && count >= 0);
  }
  assert.equal(typeof counted.cells_large_enough, "boolean");
  assert.ok(counted.steps > 0 && counted.collisions > 0);
}

test("the kernel says what it runs", () => {
  const description = kernel.describe();
  assert.match(description.version, /^\d+\.\d+\.\d+$/);
  assert.deepEqual(
    description.tests.map((described) => described.test),
    ALL_TESTS,
  );
  assert.deepEqual(
    description.tests.filter((described) => described.browser).map((described) => described.test),
    TESTS,
  );
  for (const described of description.tests) {
    assert.ok(described.title.length > 0 && described.gas.length > 0);
    const request = described.request;
    assert.equal(request.test, described.test);
    assert.ok(isNumber(request.particles) && isNumber(request.runs) && isNumber(request.seed));
    assert.ok(isNumber(request.time) && isNumber(request.beam_share));
    assert.ok(isNumber(request.beam_speed));
    assert.ok(Array.isArray(request.methods) && request.methods.length > 0);
    assert.ok(Array.isArray(request.collision_fractions));
    // A test of a flow gives its cells and its length, and a test of one
    // cell does not. Test 16 is the flow of Test 5 as it stands, and Test
    // 17 the one cell of Test 3.
    const ofAFlow = [5, 6, 8, 9, 10, 11, 12, 13, 16].includes(described.test);
    assert.equal(request.like_test ?? null, { 16: 5, 17: 3 }[described.test as number] ?? null);
    assert.equal(isNumber(request.cells) && isNumber(request.length), ofAFlow);
    assert.equal("gas" in request, ofAFlow);
  }
});

test("a result has the shape that the types give it", () => {
  for (const number of TESTS) {
    const result = kernel.run({ test: number, particles: 2000, runs: 3, seed: 7 });
    assert.equal(result.test, number);
    assert.equal(result.particles, 2000);
    assert.deepEqual(result.seeds, [7, 8, 9]);
    assert.equal(result.version, kernel.describe().version);
    assert.ok(result.title.length > 0 && result.gas.length > 0 && result.x.length > 0);
    assert.equal(typeof result.cells_large_enough, "boolean");
    assert.ok(result.notes.every((note) => typeof note === "string"));
    assert.ok(Object.values(result.parameters).every(isNumber));
    assert.ok(result.curves.length > 0);
    for (const curve of result.curves) {
      checkCurve(curve, result);
    }
    assert.ok(result.lines.length > 0);
    for (const line of result.lines) {
      assert.ok(line.name.length > 0);
      assert.equal(line.x.length, line.y.length);
      assert.ok(line.x.every(isNumber) && line.y.every(isNumber));
    }
  }
});

test("a request with nothing left out is the test as it stands", () => {
  for (const described of kernel.describe().tests.filter((described) => described.browser)) {
    const request = { ...described.request, particles: 3000, runs: 2 };
    const short: Request = { test: described.test, particles: 3000, runs: 2 };
    assert.deepEqual(kernel.run(request), kernel.run(short));
  }
});

test("a request is answered with what it asked for", () => {
  const methods: Method[] = ["hdsmc-4", "bird"];
  const result = kernel.run({
    test: 1,
    particles: 4000,
    runs: 2,
    seed: 11,
    methods,
    collision_fractions: [0.25],
    time: 1,
    beam_share: 0.2,
    beam_speed: 3,
  });
  assert.deepEqual(
    result.curves.map((curve) => [curve.method, curve.collision_fraction]),
    [
      ["hdsmc-4", 0.25],
      ["bird", 0.25],
    ],
  );
  assert.equal(result.curves[0]?.label, "H-DSMC of the fourth order");
  assert.equal(result.curves[0]?.longest_step, 0.4);
  assert.equal(result.curves[1]?.longest_step, null);
  // The start and four steps of a quarter.
  assert.deepEqual(
    result.curves[0]?.points.map((point) => point.x),
    [0, 0.25, 0.5, 0.75, 1],
  );
  assert.equal(result.parameters["particles_of_the_beam"], 800);
  assert.equal(result.parameters["beam_speed"], 3);
});

test("the kernel gives to the last digit what this machine gives", () => {
  // Every test as it stands, and two that are asked for otherwise.
  const requests: Request[] = [
    ...TESTS.map((number) => ({ test: number })),
    { test: 2, particles: 5000, runs: 5, seed: 2 ** 40, collision_fractions: [0.07, 0.9] },
    { test: 14, particles: 3000, runs: 3, methods: ["exact-weights", "hdsmc-6", "hdsmc-1"] },
  ];
  for (const request of requests) {
    const text = JSON.stringify(request);
    const inTheKernel = kernel.runText(text);
    assert.ok(inTheKernel.startsWith('{"ok":{"test":'), inTheKernel.slice(0, 200));
    assert.equal(inTheKernel, native(text), `test ${request.test} differs`);
  }
});

test("what cannot be run is refused with the reason, and the kernel goes on", () => {
  const refused: [unknown, RegExp][] = [
    [{ test: 20 }, /there is no test 20 to run/],
    [{ test: 8, runs: 1 }, /the runs must be between 2/],
    [{ test: 8, cells: 1 }, /the cells must be between 2/],
    [{ test: 8, gas: "argon" }, /the request cannot be read/],
    [{ test: 1, particles: 10 }, /the particles must be between/],
    [{ test: 1, runs: 0 }, /the runs must be between/],
    [{ test: 1, seed: 2 ** 53 }, /the seed must be below 2\^53/],
    [{ test: 1, collision_fractions: [] }, /needs a method and a collision fraction/],
    [{ test: 1, collision_fractions: [0.1, 0.1] }, /given twice/],
    [{ test: 1, collision_fractions: [-0.1] }, /is not a collision fraction/],
    [{ test: 1, methods: ["hdsmc-9"] }, /is not a method/],
    [{ test: 1, time: 0 }, /the time must be above 0/],
    [{ test: 1, beam_share: 0.9 }, /the share of the beam/],
    [{ test: 1, beam_speed: -1 }, /the speed of the beam/],
    [{ test: 1, particle: 100 }, /the request cannot be read/],
    [{}, /there is no test 0 to run/],
  ];
  for (const [request, why] of refused) {
    assert.throws(
      () => kernel.run(request as Request),
      (failure: unknown) =>
        failure instanceof KernelError && !failure.broken && why.test(failure.message),
      JSON.stringify(request),
    );
    assert.equal(kernel.runText(JSON.stringify(request)), native(JSON.stringify(request)));
  }
  assert.match(kernel.runText("not a request"), /^\{"error":"the request cannot be read/);
  // After all of that it still runs.
  assert.equal(kernel.run({ test: 14, particles: 1000, runs: 1 }).test, 14);
});

test("a step too long for a method is left out, and not refused", () => {
  const result = kernel.run({
    test: 1,
    particles: 2000,
    runs: 1,
    methods: ["nanbu", "hdsmc-3", "bird"],
    collision_fractions: [0.5, 0.75, 2],
    time: 6,
  });
  assert.deepEqual(
    result.curves.map((curve) => `${curve.method} ${curve.collision_fraction}`),
    ["nanbu 0.5", "nanbu 0.75", "hdsmc-3 0.5", "bird 0.5", "bird 0.75", "bird 2"],
  );
});

test("a flow leaves out a method that has no room at a step, and says so", () => {
  const result = kernel.run({ test: 8, particles: 4000, runs: 2, time: 20, settle: 10 });
  const run = result.curves.map((curve) => `${curve.method} ${curve.collision_fraction}`);
  assert.ok(run.includes("hdsmc-3 0.3") && run.includes("hdsmc-2 0.5"));
  assert.ok(!run.includes("hdsmc-3 0.5"));
  assert.ok(result.notes.some((note) => /third order is left out at a step of 0.5/.test(note)));
  // One point for each cell of the slab, against the depth.
  assert.equal(result.curves[0]?.points.length, result.parameters["cells"]);
  assert.match(result.x, /depth/);
});

test("another kernel can be loaded from one that is compiled", async () => {
  const another = await Kernel.load(kernel.module);
  const request: Request = { test: 4, particles: 2000, runs: 2 };
  assert.deepEqual(another.run(request), kernel.run(request));
  await assert.rejects(Kernel.load(new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0])), KernelError);
});

test("a test as it stands is run in about the time that a page has", () => {
  // In Node on this machine, which is some three times as fast as a phone.
  for (const number of TESTS) {
    const start = performance.now();
    const result = kernel.run({ test: number });
    const seconds = (performance.now() - start) / 1000;
    console.log(
      `test ${number}: ${seconds.toFixed(2)} s for ${result.seeds.length} runs of ${result.particles} particles`,
    );
    assert.ok(result.cells_large_enough);
    assert.ok(seconds < 1.5, `test ${number} took ${seconds.toFixed(2)} s`);
  }
});
