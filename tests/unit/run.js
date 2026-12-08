/*
 * Runs every tests/unit/*.test.js with node:test. Works on Node 16.17+/18+
 * without glob support in `node --test`: requiring the files registers their
 * tests and node:test runs them when the process ends.
 */
const fs = require("fs");
const path = require("path");

process.env.NODE_ENV = "test";
// Keep the TAP/spec output readable; PIPECRAFT_TEST_VERBOSE=1 shows app logs.
if (!process.env.PIPECRAFT_TEST_VERBOSE) {
  console.log = console.warn = console.debug = () => {};
}
for (const file of fs.readdirSync(__dirname).sort()) {
  if (file.endsWith(".test.js")) {
    require(path.join(__dirname, file));
  }
}
