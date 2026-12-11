// The tests of the H-DSMC article for a page.
//
// `Hdsmc` is what a page uses: it runs a test in a worker and hands back
// the result. `Kernel` is the same kernel in the caller's own thread, for
// a worker of one's own or for Node. No physics is written here: every
// number comes from the kernel, which is the Rust of `crates/`.

export { Hdsmc } from "./client.ts";
export type { HdsmcOptions } from "./client.ts";
export { Kernel, KernelError } from "./kernel.ts";
export type { KernelSource } from "./kernel.ts";
export type {
  Counted,
  Curve,
  Described,
  Description,
  Line,
  Measured,
  Method,
  Order,
  Point,
  Ran,
  Request,
  TestNumber,
  TestResult,
} from "./types.ts";
