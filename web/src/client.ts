// The tests of the article for a page: the kernel is loaded in a worker,
// a test is run there, off the main thread, and its result is handed back.

import { KernelError } from "./kernel.ts";
import type { Description, Ran, Request } from "./types.ts";
import type { Ask, Reply } from "./worker.ts";

/** A question without its number, which `Hdsmc` gives it. */
type Question =
  | { kind: "load"; kernel: string }
  | { kind: "describe" }
  | { kind: "run"; request: Request };

/** Where the two files of the kernel are. */
export interface HdsmcOptions {
  /** The address of the kernel, `hdsmc.wasm`. */
  kernel: URL | string;
  /**
   * The address of the worker, `worker.js`, or a worker made from it.
   * Left out, it is the `worker.js` beside this file.
   */
  worker?: URL | string | Worker;
}

interface Waiting {
  resolve(reply: Reply & { ok: true }): void;
  reject(failure: Error): void;
}

/**
 * The tests of the article, run off the main thread.
 *
 * ```ts
 * const hdsmc = new Hdsmc({ kernel: "/hdsmc/hdsmc.wasm" });
 * const { result, seconds } = await hdsmc.run({ test: 1 });
 * ```
 *
 * Requests are run one after another, in the order they were made.
 */
export class Hdsmc {
  readonly #worker: Worker;
  readonly #waiting = new Map<number, Waiting>();
  readonly #loaded: Promise<unknown>;
  #asked = 0;
  #stopped = false;

  constructor(options: HdsmcOptions) {
    const worker = options.worker;
    if (worker === undefined) {
      this.#worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
    } else if (typeof worker === "string" || worker instanceof URL) {
      this.#worker = new Worker(worker, { type: "module" });
    } else {
      this.#worker = worker;
    }
    this.#worker.onmessage = (event: MessageEvent<Reply>) => this.#answered(event.data);
    this.#worker.onerror = (event) => {
      event.preventDefault();
      this.#fail(new KernelError(`the worker failed: ${event.message || "it could not be started"}`, true));
    };
    // The worker reads the address from where it is itself, so it is
    // given in full.
    const kernel = new URL(options.kernel, globalThis.location?.href).href;
    this.#loaded = this.#ask({ kind: "load", kernel });
    // A failure to load is told to whoever asks next, not to nobody.
    this.#loaded.catch(() => {});
  }

  /** Resolves once the kernel is loaded, and rejects if it cannot be. */
  async ready(): Promise<void> {
    await this.#loaded;
  }

  /** The version of the code, and the tests that can be run. */
  async describe(): Promise<Description> {
    await this.#loaded;
    const reply = await this.#ask({ kind: "describe" });
    if (reply.kind !== "describe") {
      throw new KernelError("the worker answered another question");
    }
    return reply.description;
  }

  /** Runs a test, and gives its result with the time it took. */
  async run(request: Request): Promise<Ran> {
    await this.#loaded;
    const reply = await this.#ask({ kind: "run", request });
    if (reply.kind !== "run") {
      throw new KernelError("the worker answered another question");
    }
    return { result: reply.result, seconds: reply.seconds };
  }

  /**
   * Stops the worker, in the middle of a test if one is running. Whatever
   * was asked and not yet answered is rejected, and nothing more can be
   * asked.
   */
  stop(): void {
    this.#worker.terminate();
    this.#fail(new KernelError("the tests were stopped", true));
  }

  #ask(question: Question): Promise<Reply & { ok: true }> {
    if (this.#stopped) {
      return Promise.reject(new KernelError("the tests were stopped", true));
    }
    const id = ++this.#asked;
    const ask: Ask = { id, ...question };
    return new Promise((resolve, reject) => {
      this.#waiting.set(id, { resolve, reject });
      this.#worker.postMessage(ask);
    });
  }

  #answered(reply: Reply): void {
    const waiting = this.#waiting.get(reply.id);
    if (waiting === undefined) {
      return;
    }
    this.#waiting.delete(reply.id);
    if (reply.ok) {
      waiting.resolve(reply);
    } else {
      waiting.reject(new KernelError(reply.error, reply.broken));
    }
  }

  #fail(failure: Error): void {
    this.#stopped = true;
    for (const waiting of this.#waiting.values()) {
      waiting.reject(failure);
    }
    this.#waiting.clear();
  }
}
