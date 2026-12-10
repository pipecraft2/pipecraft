// Node cannot import the app's extensionless `./hostInfo` specifiers or `@/` aliases.
// Registered by tests/esm-register.mjs for the engine smoke test and pipeline tests.
function isAppSource(parentURL) {
  if (!parentURL || parentURL.includes("/node_modules/")) return false;
  return /\/(src|tests)\//.test(parentURL);
}

export function resolve(specifier, context, nextResolve) {
  if (specifier.startsWith("@/")) {
    const bare = specifier.slice(2);
    const withExt = /\.(?:js|mjs|cjs|json|vue)$/.test(bare) ? bare : `${bare}.js`;
    return nextResolve(new URL(`../src/${withExt}`, import.meta.url).href, context);
  }
  if (
    isAppSource(context.parentURL) &&
    /^\.{1,2}\//.test(specifier) &&
    !/\.(?:js|mjs|cjs|json|node)$/.test(specifier)
  ) {
    return nextResolve(`${specifier}.js`, context);
  }
  return nextResolve(specifier, context);
}
