# web

The tests of the article for a page: the TypeScript between the WebAssembly kernel and the browser. It loads the kernel, runs a test off the main thread, and hands back the result with its types. No physics is written here; every number comes from the kernel, which is the Rust of [../crates](../crates).

## Build and check

With Rust and Node installed:

```bash
npm install
```

```bash
npm run build
```

```bash
npm test
```

`npm run build` compiles the kernel to `dist/hdsmc.wasm` and the TypeScript to `dist/`. `npm test` builds the kernel and the native tests again, then checks in Node that the kernel loads, that its answers have the shapes of [src/types.ts](src/types.ts), that it gives to the last digit what the native build gives, and how long each test takes. `npm run check` checks the types of the source and of the checks.

To try it in a browser, with the worker:

```bash
npm run serve
```

and open the address it prints. The page in [demo](demo) runs each test that is sized for a page as it stands, and lists the last point of every curve. It is a check of the kernel, not a figure of the article.

## Use

A page needs the three files of `dist/` that are not maps or types: `index.js` with the files it imports, `worker.js`, and `hdsmc.wasm`.

```ts
import { Hdsmc } from "./dist/index.js";

const hdsmc = new Hdsmc({ kernel: "/hdsmc/hdsmc.wasm" });

// The tests that can be run, each with the request it runs with as it stands.
const { version, tests } = await hdsmc.describe();

// Only the number of the test is needed. Whatever else is given replaces
// what the test would run with.
const { result, seconds } = await hdsmc.run({ test: 1 });
const fewer = await hdsmc.run({ test: 1, methods: ["bird", "hdsmc-2"], runs: 4, seed: 7 });

for (const curve of result.curves) {
  // curve.label, curve.collision_fraction, and for each point:
  // x, measured.mean, measured.error, exact, predicted, off
}
```

- `describe()` lists every test of the kernel, and marks with `browser` the ones that are sized for a page as they stand: Tests 1 to 4, 7, 8 and 14, which take a second or less. The others (the viscosity, the heat conduction, the wall set in motion, the cylinders and the two flows of the mixture) can be asked for too, but as they stand they take minutes, and the article shows them from runs made ahead of time. Test 15 is listed and cannot be run in a page: it times a collision step on several processors, and a page has one thread. Tests 16 and 17 are beyond the article: they make the runs of earlier tests with other methods and at longer steps (the request says which with `like_test`), and are sized for runs made ahead of time. Test 18 is beyond the article too: it checks the bound on the error of a step that `error-bound.md` proves, and as it stands it takes a few seconds. So does Test 19, the last of them: charged particles coming to rest, with the methods on the gas that the schemes of plasma physics make (`charged-particles.md`).
- Requests are run one after another in a worker, so a test does not hold up the page. `stop()` ends the worker, in the middle of a test if need be.
- A request that cannot be run is rejected with a `KernelError` that says why, and the next request is run as usual.
- `result.cells_large_enough` is false if a cell was too small for the steps of a method. Such a result is not to be shown as a result of the method; `result.notes` says which method it was.
- The same request gives the same result on every machine and in every browser.
- The worker is the `worker.js` beside `client.js`. A bundler that moves it needs its address: `new Hdsmc({ kernel, worker })`.

[src/kernel.ts](src/kernel.ts) is the kernel without a worker, for a worker of one's own or for Node: `const kernel = await Kernel.load(bytes); kernel.run({ test: 1 })`.

## The names

The names of a request and of a result are the ones that the Rust writes (`collision_fractions`, `cells_large_enough`), so that nothing is renamed on the way. [src/types.ts](src/types.ts) has them all, with what each means.
