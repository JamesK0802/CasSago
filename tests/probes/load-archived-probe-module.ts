/** Explicitly enabled historical probes may depend on the separate benchmarks
 * archive. Resolve its artifacts when the probe runs so default collection
 * works in a standalone product checkout. */
export function loadArchivedProbeModule(path:string) {
 const archive=new URL('../../../benchmarks/',import.meta.url);
 const url=new URL(path,archive);
 return import(/* @vite-ignore */ url.href);
}
