// The worker that holds the kernel, so that a test runs off the main
// thread. It is started and spoken to by `Hdsmc` (client.ts) alone.

import { Kernel, KernelError } from "./kernel.ts";
import type { Description, Request, TestResult } from "./types.ts";

/** What the page asks of the worker. */
export type Ask =
  | { id: number; kind: "load"; kernel: string }
  | { id: number; kind: "describe" }
  | { id: number; kind: "run"; request: Request };

/** What the worker answers, under the number of the question. */
export type Reply =
  | { id: number; ok: true; kind: "load" }
  | { id: number; ok: true; kind: "describe"; description: Description }
  | { id: number; ok: true; kind: "run"; result: TestResult; seconds: number }
  | { id: number; ok: false; error: string; broken: boolean };

/** The little of a worker's own scope that is used here. */
interface Scope {
  onmessage: ((event: MessageEvent<Ask>) => void) | null;
  postMessage(reply: Reply): void;
}

const scope = globalThis as unknown as Scope;

let kernel: Promise<Kernel> | null = null;

/** The kernel, once it is loaded. */
async function ready(): Promise<Kernel> {
  if (kernel === null) {
    throw new KernelError("the kernel has not been loaded");
  }
  return kernel;
}

async function answer(ask: Ask): Promise<Reply> {
  switch (ask.kind) {
    case "load": {
      kernel = Kernel.load(ask.kernel);
      await kernel;
      return { id: ask.id, ok: true, kind: "load" };
    }
    case "describe": {
      const description = (await ready()).describe();
      return { id: ask.id, ok: true, kind: "describe", description };
    }
    case "run": {
      const loaded = await ready();
      const start = performance.now();
      try {
        const result = loaded.run(ask.request);
        const seconds = (performance.now() - start) / 1000;
        return { id: ask.id, ok: true, kind: "run", result, seconds };
      } catch (failure) {
        if (failure instanceof KernelError && failure.broken) {
          // The next request gets a kernel that has not failed.
          kernel = Kernel.load(loaded.module);
        }
        throw failure;
      }
    }
  }
}

scope.onmessage = (event) => {
  const ask = event.data;
  answer(ask).then(
    (reply) => scope.postMessage(reply),
    (failure: unknown) =>
      scope.postMessage({
        id: ask.id,
        ok: false,
        error: failure instanceof Error ? failure.message : String(failure),
        broken: failure instanceof KernelError && failure.broken,
      }),
  );
};
