// The WebAssembly kernel, loaded and asked in the thread of the caller.
//
// This is the whole of the border with the kernel: text goes in and comes
// out as bytes in the kernel's own memory, as `crates/browser` sets out.
// On a page the kernel is used through `Hdsmc` (client.ts), which keeps it
// in a worker so that a test does not hold up the page.

import type { Description, Request, TestResult } from "./types.ts";

/** The kernel would not run a request, or could not. */
export class KernelError extends Error {
  /**
   * Whether the kernel itself failed. It is then of no more use, and a new
   * one is to be loaded: `Kernel.load(kernel.module)`.
   */
  readonly broken: boolean;

  constructor(message: string, broken = false) {
    super(message);
    this.name = "KernelError";
    this.broken = broken;
  }
}

/** Where a kernel comes from: its bytes, or where they are fetched. */
export type KernelSource =
  | WebAssembly.Module
  | BufferSource
  | Response
  | Promise<Response>
  | URL
  | string;

/** What the kernel offers, by the names of `crates/browser`. */
interface Offered {
  memory: WebAssembly.Memory;
  hdsmc_alloc(length: number): number;
  hdsmc_free(place: number, length: number): void;
  hdsmc_run(place: number, length: number): number;
  hdsmc_describe(): number;
}

/** The bytes that give the length of an answer, ahead of its text. */
const LENGTH_BYTES = 4;

async function compile(source: KernelSource): Promise<WebAssembly.Module> {
  if (source instanceof WebAssembly.Module) {
    return source;
  }
  if (source instanceof ArrayBuffer || ArrayBuffer.isView(source)) {
    return WebAssembly.compile(source);
  }
  const response = await (typeof source === "string" || source instanceof URL
    ? fetch(source)
    : source);
  if (!response.ok) {
    throw new KernelError(
      `the kernel could not be fetched: ${response.status} ${response.statusText}`,
      true,
    );
  }
  return WebAssembly.compile(await response.arrayBuffer());
}

function offered(instance: WebAssembly.Instance): Offered {
  const exports = instance.exports;
  const names = ["hdsmc_alloc", "hdsmc_free", "hdsmc_run", "hdsmc_describe"];
  const complete =
    exports["memory"] instanceof WebAssembly.Memory &&
    names.every((name) => typeof exports[name] === "function");
  if (!complete) {
    throw new KernelError("this is not the kernel of the tests", true);
  }
  return exports as unknown as Offered;
}

/** The tests of the article, ready to run. */
export class Kernel {
  /** The compiled kernel, from which another can be loaded at once. */
  readonly module: WebAssembly.Module;
  #offered: Offered | null;

  private constructor(module: WebAssembly.Module, offered: Offered) {
    this.module = module;
    this.#offered = offered;
  }

  /** Loads the kernel. */
  static async load(source: KernelSource): Promise<Kernel> {
    const module = await compile(source);
    const instance = await WebAssembly.instantiate(module, {});
    return new Kernel(module, offered(instance));
  }

  /** The version of the code, and the tests that can be run. */
  describe(): Description {
    const text = this.#ask((kernel) => kernel.hdsmc_describe());
    return JSON.parse(text) as Description;
  }

  /**
   * Runs a test. This takes as long as the test does, a second or so, and
   * nothing else happens in the thread meanwhile.
   */
  run(request: Request): TestResult {
    const answer = JSON.parse(this.runText(JSON.stringify(request))) as
      | { ok: TestResult }
      | { error: string };
    if ("error" in answer) {
      throw new KernelError(answer.error);
    }
    return answer.ok;
  }

  /**
   * Runs the test that a request written as JSON asks for, and gives the
   * answer as the kernel wrote it: `{"ok": result}` or `{"error": why}`.
   */
  runText(request: string): string {
    const bytes = new TextEncoder().encode(request);
    return this.#ask((kernel) => {
      const place = kernel.hdsmc_alloc(bytes.length);
      try {
        new Uint8Array(kernel.memory.buffer).set(bytes, place);
        return kernel.hdsmc_run(place, bytes.length);
      } finally {
        kernel.hdsmc_free(place, bytes.length);
      }
    });
  }

  /** Calls the kernel, reads the answer it points to, and gives it back. */
  #ask(call: (kernel: Offered) => number): string {
    const kernel = this.#offered;
    if (kernel === null) {
      throw new KernelError("the kernel failed earlier and must be loaded again", true);
    }
    try {
      const place = call(kernel);
      // Only now: the memory may have grown, and is then another buffer.
      const memory = kernel.memory.buffer;
      const length = new DataView(memory).getUint32(place, true);
      const text = new TextDecoder().decode(
        new Uint8Array(memory, place + LENGTH_BYTES, length),
      );
      kernel.hdsmc_free(place, LENGTH_BYTES + length);
      return text;
    } catch (failure) {
      // The kernel stopped in the middle of its work, and what it holds
      // can no longer be trusted.
      this.#offered = null;
      const why = failure instanceof Error ? failure.message : String(failure);
      throw new KernelError(`the kernel failed: ${why}`, true);
    }
  }
}
