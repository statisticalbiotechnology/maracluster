// Fails if a flag in ui/options.json is not in the help text of maracluster.
// Usage: maracluster --help 2>&1 | node src/gui/check_flags.js
const fs = require("node:fs");
const path = require("node:path");

const help = fs.readFileSync(0, "utf8");
const options = JSON.parse(fs.readFileSync(path.join(__dirname, "ui", "options.json"), "utf8"));
const missing = options.map(o => o.flag).filter(f => !new RegExp("(^|\\s|,)" + f + "(\\s|$|,)", "m").test(help));
if (missing.length) {
  console.error("Not in maracluster --help: " + missing.join(" "));
  process.exit(1);
}
console.log("All " + options.length + " flags of options.json are in maracluster --help.");
